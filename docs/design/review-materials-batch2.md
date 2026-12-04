# Review: materials W-65 and W-66, correctness and science

Branch reviewed: `materials-review-b2` at `699ac94` (the merged `more-lirbaries` state).
Workflows: `workflows/materials/w06-mlff-mpmorph` (W-65) and `workflows/materials/w07-mlff-approxneb` (W-66).
Upstream: atomate2 0.1.8, emmet-core 0.88.3, pymatgen 2026.10.24, ase 3.30.0 and mace-torch 0.3.17, read
from the engineers' `.horus_uv_env_w65`/`_w66` (same pins as the conventions doc). horus-runtime 0.12.0
was read from the workflow `.venv`.
This was a read-only review. No workflow code was changed and no full workflow was run. The numbers
below come from the engineers' runs in their worktrees.

## Summary

| Severity | Count |
|---|---|
| blocker | 1 |
| major | 1 |
| minor | 11 |

Both workflows call the same atomate2 functions as upstream, with the same defaults, except for
the approved deviations and the findings below. The blocker and the major finding are both in
W-65's volume search:
- B1: an MD that blows up is not caught, and its pressure goes into the P-V fit (the known gap).
- M1: the extra-MD rule copied from upstream compresses to at most 1/8 of the packed volume when
  V0 is below the grid. "Bracketed" can also be reported for a V0 on the wrong side of the grid.

W-66 is faithful. Its findings are about visibility (partial hops, unconverged relaxes, CHGCAR
not checked) and naming.

Checks run:
- `--selftest` passes for all 4 scripts: `mpmorph.py`, W-65 `report.py`, `neb.py` and W-66 `report.py`.
- `.github/scripts/check_sanitized.py` (horus-runtime 0.12.0) reports `clean` for both YAMLs.
- Every `number` artifact has `min`/`max`/`step`, with the default in range and on the step grid
  (checked with a script).
- Wiring: every task input has exactly one edge, every map has one folder output, and the
  `over`/`as` ids match their inputs.
- `horus package` on W-66 keeps the 0-byte `examples/no_chgcar` in the zip.
- `/code-review high` on both folders. Its findings were checked against the source; two were
  dropped as wrong (see the end of this doc).

## Engineer numbers

### W-65 (Si32, MACE-MP-0, 3000 K, defaults)
| Quantity | Value |
|---|---|
| Grid mean pressures, strain −0.10 … +0.10 | 220.9, 79.4, 7.3, −10.6, −16.3 kbar |
| V0 (bracketed, 0 extra MDs) | 678.8 Å³ = 21.21 Å³/atom |
| Density at V0 (3000 K liquid) | 2.198 g/cm³ |
| B0 / B′ of the liquid | 17.4 GPa / 6.82 |
| Production mean T / P | 2928 K / 5.2 kbar |
| Amorphous density / E after fast quench | 2.318 g/cm³ / −5.077 eV/atom |

The pressures change sign between s2 and s3, so V0 is a real interpolation. The table shows why
the approved second-half mean is worth it. At +0.10 the final-frame pressure is +0.96 kbar, but
the second-half mean is −16.3 kbar. With upstream's final frame, the top point would have had the
wrong sign. Each point is only 300 steps (0.6 ps) on 32 atoms, so expect noisy pressures. Record
the values; do not tune them.

### W-66 (Li in 8-atom Si, MACE-MP-0, linear path)
- Forward and reverse barriers are 0.6676 eV on both hops (0+1 and 0+2), and the two agree to 1e-14 eV.
- Both hops are symmetry-equivalent T → H → T paths, so this agreement is a good consistency check.
- The profile is symmetric, with its maximum at the middle image (the hexagonal site, as the selftest asserts).
- By symmetry the straight T-H-T line is the exact path, so linear interpolation loses nothing on
  this example.
- With `fix_two_atoms`, the working ion moved by at most 9e-16 Å in every image relax.

## Approved deviations: are they in the README?

| W | Deviation | In the README |
|---|---|---|
| W-65 | float32 MACE MD (relaxes and static stay float64) | yes, `README.md:32` |
| W-65 | second-half mean pressure | yes, `README.md:32` |
| W-65 | `initial_strain` 0.1 (upstream 0.2) | yes, parameter table `:43` |
| W-65 | 300 convergence steps (upstream 5000) / 1000 production steps (upstream 1000) | yes, `:44-45` |
| W-65 | 3000 K | yes, `:42` (upstream has no default temperature) |
| W-65 | 5-volume grid (upstream 3 = `min_data_points`), at most 3 extra MDs (upstream 20) | **no**: the README gives 5 and 3, but not that they differ from upstream (m2) |
| W-66 | linear interpolation by default | yes, `README.md:11` |
| W-66 | optional `host_chgcar` | yes, `:11`, `:28`, `:40` |
| W-66 | endpoints relaxed inline in one task | not called a deviation, but `:17` describes it correctly; no science effect |

## W-66 `examples/no_chgcar`: is a 0-byte default sound?

Yes. Keep it, and add the checks in m8.
- horus-runtime 0.12.0 has no optional input:
  - `FileArtifact` (`horus_builtin/artifact/file.py`) and `BaseArtifact` have no optional or required flag.
  - Inputs need a file at their path.
- The only other ways to make a step conditional are edge conditions or `BranchRouter`
  (`horus_builtin/workflow/branch.py`). Here that would mean two `images` tasks feeding one map,
  which is a heavier graph for one `if`.
- "Empty means off" is already a repo pattern: W-08 ampliseq `input_mirror` defaults to `""`.
- The empty file survives `horus package` (checked: `examples/no_chgcar 0` in the zip).

The weak spot is the UX, not the mechanism. After uploading a CHGCAR, the only way back to linear
interpolation is to upload an empty file. The fix in m8 adds an explicit `image_path` choice.

## Findings

Paths are relative to `workflows/materials/`.

### B1 (blocker) `w06-mlff-mpmorph/scripts/mpmorph.py:54-70`: a blown-up MD is not caught, and its pressure feeds the fit

**Problem.**
- `run_md` never checks the trajectory. A NaN or inf pressure happens to trip the unrelated assert
  at `:68`, because `abs(nan - nan) < 1e-6` is False. That fails the task with a misleading
  `AssertionError`.
- A finite but absurd value, such as the engineer's ~1e14 kbar, passes. It goes into
  `md.json`, `MPMorphPVPostProcess` fits it, and `fit_volume` reports a V0 and B0 with
  `bracketed: true`. The run completes and the output is wrong.
- The same `run_md` serves `eq_md`, the extra MDs inside `fit_volume`, `production` and every
  slow-quench hold. A blow-up in production also flows into the quench and the reported amorphous
  density.
- Upstream has no check either, but upstream does not take a mean over the trajectory.
- `initial_strain` accepts up to 0.3. The upstream default 0.2 also gives a 0.512× volume point.
  M1's extra MDs reach ≤ 0.125×. All of these are within the workflow's own parameter ranges.
- I did not reproduce a blow-up, because the task rules exclude running MD on the shared host.
  The gap is clear from the code.

**Is the engineer's test enough?** Failing when the second-half mean T is non-finite or above
2× target is necessary but not sufficient:
- atomate2's Langevin friction is 10 ps⁻¹, about 50 steps at 2 fs (`ase/md.py:289`).
- So if atoms fall into a force-field hole, the thermostat can bring T back to target while they
  stay fused. T then looks normal, and the virial pressure is huge.
- Add a finite check, a pressure bound and a minimum-distance check on the final frame.

**Fix.** Add this to `mpmorph.py` and call it in `run_md` before the assert at `:68`. Then the
check covers all four callers:

```python
MAX_T_RATIO = 2.0  # second-half mean T above 2x target: the run heated up, not thermostatted
MAX_ABS_P_KBAR = 1e4  # 1 TPa; real MPMorph grid points are a few hundred kbar
MIN_DIST_A = 0.5  # no real bond is shorter (H2 is 0.74 A); shorter means fused atoms


def check_md(rows: list[dict], final: Structure, target_t: float) -> None:
    """Stop on a blown-up MD instead of passing its pressure on."""
    half = rows[len(rows) // 2:]
    vals = np.array([[r["epot_eV"], r["temperature_K"], r["pressure_kbar"]] for r in rows], float)
    t_mean = float(np.mean([r["temperature_K"] for r in half]))
    p_mean = float(np.mean([r["pressure_kbar"] for r in half]))
    d = final.distance_matrix + np.eye(len(final)) * 1e9
    dmin = float(d.min())
    if (not np.isfinite(vals).all() or not t_mean <= MAX_T_RATIO * target_t  # `not <=` also catches NaN
            or abs(p_mean) > MAX_ABS_P_KBAR or dmin < MIN_DIST_A):
        print(f"MD blew up at V={final.volume:.1f} A^3: mean T {t_mean:.4g} K (target {target_t:g} K), "
              f"mean P {p_mean:.4g} kbar, min distance {dmin:.2f} A. "
              "Lower initial_strain or temperature_K, or choose another force field.", file=sys.stderr)
        raise SystemExit(3)
```

- In `run_md`, call `check_md(rows, doc.output.structure, temperature)`. For the slow quench, this
  compares each hold with its own temperature.
- Keep `eq_md` on the default `on_item_failure: fail`, so a blow-up stops the run with the message
  above. Do not use `drop` here. A dropped volume would hide the problem, and it would also trigger m1.
- If the coordinator later prefers fitting the remaining volumes: `drop_exit_codes: [3]` works
  without `on_item_failure: drop` (`horus_builtin/workflow/map.py:315-320`). It needs m1 fixed
  first, and `fit_volume` must list the dropped slots in `pv_fit.json` and the report.
- Selftest: rows with T = 3000 then 1e7 K exit with code 3. Diamond Si `* 2` with flat T = 3000 K
  and P = 10 kbar passes. A two-atom cell with atoms 0.3 Å apart exits.

### M1 (major) `w06-mlff-mpmorph/scripts/mpmorph.py:153-173`: the extra-MD rule compresses to ≤ 1/8 volume, and "bracketed" can report a wrong V0

**Problem.** `equilibrate` follows `EquilibriumVolumeMaker.make` (`common/flows/mpmorph.py:139-151`)
exactly, including `min_strain = 0.5`. Two things go wrong:

1. **Below the grid.** When V0 < Vmin, the extra MD uses linear strain `−(|eps0| + 0.5)`. That is
   a linear factor of at most 0.5, so the volume is at most **1/8 of the packed cell**. The strain
   is computed against Vmin but applied to the packed cell (upstream does the same).
   - Example: the fit gives V0 = 455 Å³ just under the default grid (Vmin 466.6 Å³ for 640 Å³ packed).
   - The port runs an extra MD at strain −0.508, which is **2.38 Å³/atom** for Si (checked with
     `equilibrate` and a synthetic pressure function, no force field).
   - Any MLFF blows up there (B1). The port's own guard `1 + eps < 0.3` (`:169`) fires only when
     |eps0| > 0.2, so it never covers this case.
   - The docstring calls both `initial_strain` (0.2, applied as 20 %) and `min_strain`
     "percentage", so 0.5 is meant as 50 % linear strain. The problem is the rule itself, not a
     unit slip.
2. **Wrong side, labelled bracketed.**
   - Input: exact Birch-Murnaghan pressures with V0 = 440 Å³, B0 174 kbar and B′ 6.8 (the
     engineer's fit), on the default grid. All five pressures are negative.
   - The fit puts V0 at 1160 Å³, above the grid. The rule then adds an MD at +0.609.
   - Result: `{'V0': 1160.6, 'bracketed': True, 'extra_mds': 1}`. The true V0 was 440.
   - P(V) under tension passes through a spinodal minimum, so a fit on one side of the grid can put
     V0 on the wrong side. `bracketed` tests only the fitted V0, not the data.

Upstream behaves the same way, so this is not a porting error. Still, with an MLFF it either
crashes the run (after B1) or returns a wrong V0 while reporting it as bracketed.

**Fix.** This adds a deviation from upstream, so it needs a coordinator decision. Then add one
README line.
- Read the side from the measured pressures, not from the fit:
  - All mean pressures negative means V0 is below the grid.
  - All positive means V0 is above it.
  - `bracketed` holds only when `Vmin <= V0 <= Vmax` **and** `min(P) < 0 < max(P)`.
- Below the grid, either stop with a clear message ("every grid pressure is negative, so V0 is below
  the grid: lower `vol_per_atom` or raise `initial_strain`"), or step one grid spacing past the
  edge (`eps = -initial_strain - initial_strain / 2` from the packed cell) instead of
  `−(|eps0| + 0.5)`.
- Above the grid, keep upstream's rule (the selftest case with V0 = 260 passes). Take eps0 from Vmax
  even when the fitted V0 is on the wrong side: `eps0 = max((V0 / Vmax) ** (1/3) - 1, 0)`.
- Add both probes above to the selftest. V0 = 440 must not come back bracketed at 1160, and no
  extra MD may go below about 0.5× the packed volume.

### m1 (minor) `w06-mlff-mpmorph/scripts/mpmorph.py:180-181`: grid strains are matched by position, not by slot

**Problem.** `points[i]` gets `strains[i]` from the sorted slot order. That is correct only while
all five slots exist. If a slot is ever missing (`drop` or `drop_exit_codes`, see B1), every later
point gets the wrong `linear_strain` in `pv_points.csv`. Today the map fails instead, so this is
latent.

**Fix.** `strains[int(p.parent.name.lstrip("s"))]`. Or have `pack` write the strain into each
`s{i}.json` sidecar, and have `md` copy it into `md.json`.

### m2 (minor) `w06-mlff-mpmorph/README.md:9,32`: two approved deviations and one port-only guard are not called deviations

**Problem.**
- The README says "a grid of five volumes" and "at most three" extra MDs, but not that upstream
  uses 3 grid volumes (`min_data_points`) and allows 20 attempts.
- The port-only collapse guard (`mpmorph.py:169`) is not mentioned.
- The slow quench always starts at 3000 K whatever `temperature_K` is. Upstream
  `SlowQuenchMaker` behaves the same way, but a user who sets 2000 K will not expect the quench to
  reheat to 3000 K.

**Fix.** Extend the "Differences from atomate2" sentence: "five grid volumes instead of three, at
most three extra MDs instead of 20". Add one line: "the slow quench starts at 3000 K whatever the
MD temperature". If M1 is adopted, describe the new rule.

### m3 (minor) `w06-mlff-mpmorph/scripts/mpmorph.py:311,314,323`: integer arguments reject "300.0"

**Problem.**
- `--atoms`, `--n-volumes` and `--steps` use `type=int`.
- `NumberArtifact.value` is `int | float` (`horus_builtin/artifact/number.py`) and is written with
  `json.dump`, so a value stored as 300.0 reaches the script as `300.0`. `int("300.0")` raises.
- W-60, W-66 (`neb.py:332`) and W-67 guard against this for this reason.
- I did not confirm that the hosted UI sends floats. The defaults run fine.

**Fix.** `as_int = lambda x: int(float(x))` as in `neb.py:332`, and use it for these three arguments.

### m4 (minor) `w06-mlff-mpmorph/workflow.yaml:63,109,119,129`: parameter ranges go past what the defaults support

**Problem.**
- `initial_strain` max 0.3 puts the smallest grid volume at 0.343× the packed cell, which is
  likely to blow up (B1).
- The engineer's production took 222 s for 1000 steps (about 0.22 s/step, 32 atoms, 4 threads), so
  the 2 h `_cpu` walltime holds about 32k steps.
  - `n_steps_production` allows 1,000,000, and `traj_interval = 1` keeps every frame in memory.
  - `n_steps_convergence` allows 100,000 per clone, and `fit_volume` can run three of them in a row.
- `target_atoms` max 500 is well above the about 100 atoms that the conventions doc's
  `memory_gb: 4` covers (section 7). Memory was not measured here.

**Fix.**
- Cap `initial_strain` at 0.2 (the upstream default).
- Cap `n_steps_convergence` at 20,000 and `n_steps_production` at 30,000. Otherwise raise the
  walltime of `production` and `fit_volume` and say so in the YAML comment.
- Cap `target_atoms` at about 200, or point to `_gpu` in the description.

### m5 (minor) `w06-mlff-mpmorph/workflow.yaml:39-43`, `w07-mlff-approxneb/workflow.yaml:39-43`: `_env_gpu` drops the thread caps

**Problem.** This is the same issue as m5 in `review-materials-science.md`. `<<: *env` merges only
the top level, so `env: {UV_TORCH_BACKEND: auto}` replaces the whole `env` map, and the
`OMP`/`MKL`/`OPENBLAS` caps are lost.

**Fix.** Repeat the three thread variables under `_env_gpu.env`, or use the comment-only form of the
other workflows. Do the same as the fix for W-60.

### m6 (minor) `w07-mlff-approxneb/scripts/neb.py:36-40,163-177`, `README.md:47`: relaxes use fmax 0.1, and unconverged relaxes count as done

**Problem.**
- Host, endpoint and image relaxes use the default `ForceFieldRelaxMaker`: FIRE, fmax 0.1 eV/Å,
  500 steps (`ase/utils.py:406`, `forcefields/jobs.py:130`).
- `ForceFieldApproxNebFromEndpointsMaker.from_force_field_name` does the same, so this is faithful.
- But the README does not say so (the same issue as m2 in the earlier review), and a barrier is
  more sensitive to this than an EOS.
- A relax that hits 500 steps without converging still writes `relax.json` and counts in
  `images_ok`. `doc.is_force_converged` is thrown away. Upstream does the same.
- The same applies to W-65's fast quench (`mpmorph.py:241-244`).

**Fix.**
- Add one README line: "Relaxes use atomate2's default force threshold (0.1 eV/Å, 500 steps)."
- Write `is_force_converged` into `relax.json` and `endpoints.json`, and add an
  `images_unconverged` column to `barriers.csv`.
- Optionally expose `fmax` with the shared name and range from m7 of the earlier review.

### m7 (minor) `w07-mlff-approxneb/scripts/neb.py:213-220,244`: a hop with dropped images is "successful", and its barrier sets the headline

**Problem.**
- With `on_item_failure: drop` (`workflow.yaml:208`) and `min_images_per_hop` 3 (endpoints
  included), one surviving image out of 5 makes a hop `successful`.
- `failure` stays empty, and its barrier can become `min_forward_barrier_eV`, the report's
  headline. If the dropped image was the one at the saddle, the spline underestimates the barrier.
- Upstream (`collate_images_single_hop`) behaves the same way, and `images_ok`/`images` ("4/5")
  is in the table, so the failure is not hidden.

**Fix.**
- When `images_ok < images`, write "k of n images failed" into the `failure` column.
- Leave those hops out of `min_forward_barrier_eV`, or mark the headline "(partial)".

### m8 (minor) `w07-mlff-approxneb/scripts/neb.py:135-139`, `workflow.yaml:63-67`: the CHGCAR is never checked against the host

**Problem.**
- The pathfinder needs the CHGCAR to describe the same cell as the endpoints. Upstream guarantees
  this, because it reads the CHGCAR from the host relax directory.
- Here it is an outside upload. It is checked against nothing, and `host_relax` also changes the
  cell (V from 160.19 to 160.94 Å³ on the example).
- A CHGCAR for the primitive cell, or for another supercell, would silently give a wrong path.
- Switching back to linear interpolation needs an empty upload. A gzipped CHGCAR stored as
  `no_chgcar` would fail in `zopen` (it detects compression by extension).

**Fix.**
- In `images`, compare `chgcar.structure` with the relaxed host. Fail with a clear message unless
  the species counts match and the lattice lengths agree within 5 %.
- Add a `choice` `image_path` (`linear` default, `pathfinder`). Read the file only for
  `pathfinder`, and fail if it is empty then. Keep `examples/no_chgcar` as the file default (see
  the section above).

### m9 (minor) Naming drift against W-60 to W-64 and inside W-66

**Problem.**
- W-65 `initial_strain` is named "Volume grid strain" (`workflow.yaml:103`). It is the same
  symmetric linear strain that W-64 names `max_strain` "Maximum linear strain" (finding m8 of the
  earlier review). Keep the id, because it is upstream's field name, but use the shared name.
- W-65's step names follow three patterns: "Steps per volume MD", "Production MD steps" and "Slow
  quench steps per hold" (`:115,125,145`).
- W-65's README parameter table has an extra `atomate2` column (`README.md:36`). The other seven
  READMEs use id / Default / Meaning. The column is useful, so either add it everywhere or move
  the upstream values into the "Differences" sentence.
- W-66 `min_images_per_hop` is named "Minimum frames per hop" (`workflow.yaml:120`): the id says
  images and the name says frames.
- Text that only restates the name (ui-copy rule):
  - W-66 README rows `host_structure` "Host structure" and `sites` "Insertion sites and hops"
    (`README.md:38-39`).
  - Task descriptions "Relaxes positions and cell of the empty host." (`workflow.yaml:133`) and
    "Fixed-cell relax of each image." (`:202`).
  - The `barrier` description (`:227`) names an internal function.

**Fix.**
- Name `initial_strain` "Maximum linear strain".
- Use "<What> steps" for all three step names (for example "Volume MD steps", "Production MD steps",
  "Slow quench hold steps").
- Name `min_images_per_hop` "Minimum images per hop" and keep the endpoints note.
- README rows: give formats only (`host_structure`: "CIF, POSCAR or pymatgen JSON").
- Drop the three task descriptions.

### m10 (minor) `w06-mlff-mpmorph/scripts/mpmorph.py:55,246,253`: slow-quench energy label and two stale comments

**Problem.**
- After a slow quench, `energy_per_atom_eV` is one MD frame at 1000 K. It reaches `summary.csv` as
  `amorphous_E_per_atom_eV`, the same name as the fast quench's 0 K static energy.
- Upstream's slow quench also ends on an MD, so the data is faithful, but the label invites a wrong
  comparison.
- The comment at `:246` says "down to 500 K", but `np.arange(3000, 500, -500)` ends at 1000 K. The
  YAML label and the README say 1000 K correctly.
- The `run_md` docstring lists 3 return values, but the function returns 4.

**Fix.**
- Add `final_temperature_K` (0 or 1000) to `quench.json` and `summary.csv`, or end the slow quench
  with a `ForceFieldStaticMaker` and label that static energy.
- Fix the comment and the docstring.

### m11 (minor) `w07-mlff-approxneb/scripts/report.py:86-87`: the report contradicts itself when no hop succeeds

**Problem.** When no hop succeeds, the lead reads "No hop completed. Lowest forward barrier of 0 of
2 hops, …".

**Fix.** Write the "Lowest forward barrier of …" clause only when `best is not None`. Otherwise write
"0 of N hops completed".

## Cross-cutting note (not scored)

Every materials workflow sets a structure input's path to `examples/Si.cif`. The descriptions say
"CIF, POSCAR or pymatgen JSON", but `Structure.from_file` picks the parser from the file name. If
the hosted app stores an upload at the YAML path, a POSCAR or JSON upload will be parsed as CIF and
fail. I could not check from here how the app names uploaded files. Check it once in the E2E wave.
If it does keep the YAML path, read the content with format sniffing (try CIF, then POSCAR, then JSON).

## Verified, no finding

| W | Step | Upstream (0.1.8) | Port |
|---|---|---|---|
| W-65 | packing | `get_random_packed_structure(comp, target_atoms, vol_per_atom_source=float)`; atoms rounded up to whole formula units; packmol tol 2 Å, seed 1 | same; a float volume per atom avoids the MP lookup, as stated |
| W-65 | grid | `_apply_strain_to_structure(s, eye(3) * (1 + eps))`, `linspace(-s, s, n)` | same; n = 5 (approved) |
| W-65 | MD | `ForceFieldMDMaker`: NVT Langevin, 10 ps⁻¹, 2 fs (0.5 fs with H), `traj_interval` 1, stress with the ideal-gas term | same; built with the chosen `force_field_name`; float32 for MACE only (approved) |
| W-65 | dtype | `_DEFAULT_CALCULATOR_KWARGS` merged first, user kwargs override (`forcefields/utils.py:240`) | `default_dtype: float32` reaches `mace_mp`; other force fields get none |
| W-65 | pressure units and sign | `convert_stress_from_voigt_to_symm`: eV/Å³ × −10/GPa → kbar, compression positive; P = tr/3 | same, asserted against `doc.output.stress` every run; selftest: 1 GPa = +10 kbar |
| W-65 | fit | `MPMorphPVPostProcess` (Birch-Murnaghan p(V), `leastsq`), b0 in kbar; V0, Vmin, Vmax | same; `b0_GPa = b0_kbar / 10`; curve from `_birch_murnaghan_pressure` |
| W-65 | V0 structure | `structure.copy().scale_lattice(v0)` on the input (packed) cell | same |
| W-65 | max attempts | returns the extrapolated V0 when attempts run out | same; cap 3 (approved) |
| W-65 | fast quench | `FastQuenchMLFFMDMaker.from_force_field_name`: relax, relax, static (fmax 0.1, cell relaxed) | same |
| W-65 | slow quench | `np.arange(3000, 500, -500)` holds of `quench_n_steps`, each from the previous output | same, with the chosen force field |
| W-65 | units in outputs | Å³, g/cm³ (`Structure.density`), eV/atom, kbar, GPa | labels match the values |
| W-66 | endpoints | `get_endpoints_and_relax`: magmom removed, ion inserted at index 0, `relax_cell=False` with the image relax maker | same; endpoints relaxed in one task (approved) |
| W-66 | min hop distance | `True` gives 2 × `average_ionic_radius` (else `atomic_radius`); `get_hop_distance_from_endpoints` | same; Li gives 1.8 Å |
| W-66 | pathfinder | `get_pathfinder_results(n_images)` → `NEBPathfinder(n_images + 1).images[1:-1]` = n images | same call; linear path `interpolate(nimages=n + 1)[1:-1]` gives the same count (asserted) |
| W-66 | selective dynamics | `add_selective_dynamics_two_fixed_sites(image, mobile_index, ion)` | same; becomes `FixAtoms` on 2 sites (selftest), and the ion does not move (asserted every image) |
| W-66 | image relax | `ForceFieldRelaxMaker(force_field_name, relax_cell=False)` | same |
| W-66 | collate | `collate_images_single_hop(ion, [ep0, ep1], images, min_images_per_hop=3)`; missing images as `structure=None` | same; dropped slots become the `missing` dict |
| W-66 | barrier | emmet `BarrierAnalysis`: clamped cubic spline on `image_indices / max`, highest local maximum | same values; the plotted spline uses the same `frame_index` and `bc_type` |
| W-66 | failure states | MIN_DIST reported as `HopFailureReason`, hop state `failed` | same; −inf barriers written as empty, so `neb.json` is strict JSON |

`/code-review high` findings that were checked and dropped:
- "`ts_fraction` can be −1 with a finite barrier": emmet sets `ts_frame_index = -1` only together
  with `ts_energy = -inf`. The barrier is then −inf, so `_finite` returns None and `ts_fraction` is
  None (`neb.py:233`).
- "`get_rdf` needs ASE ≥ 3.28": `ase/geometry/rdf.py` in the resolved 3.30.0 takes
  `Atoms | Iterable[Atoms]`, and the pins resolve 3.30.0.

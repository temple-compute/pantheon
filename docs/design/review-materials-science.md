# Review: materials W-60 to W-64 and W-67, science and conventions

Branch reviewed: `materials-review-science` at `519614d` (the merged `more-lirbaries` state).
Workflows: `workflows/materials/w01-mlff-eos`, `w02-mlff-elastic`, `w03-mlff-phonons`,
`w04-mlff-gruneisen`, `w05-mlff-qha`, `w08-mlff-relax-screen`.
Upstream: atomate2 0.1.8, installed in a scratch env (`uv pip install --no-deps atomate2==0.1.8`);
pymatgen and phonopy read from the engineers' `.horus_uv_env_w6N` (same pins as the conventions doc).
This was a read-only review. No workflow code was changed and no full workflow was run.

## Summary

| Severity | Count |
|---|---|
| blocker | 0 |
| major | 2 |
| minor | 10 |

Each workflow calls the same atomate2, pymatgen and phonopy functions as its upstream Maker, with
the same defaults, except where a finding below says otherwise. The documented deviations
(`min_length` 10 instead of 20, `prefer_90_degrees` off, one supercell matrix shared by the
Grüneisen volumes) are justified and stated in the READMEs.

There are two major findings:
- W-60 leaves the relaxed cell out of the EOS fit, but upstream includes it. The effect on the
  example is 0.01 GPa, but the change is unstated, and it follows a wrong line in the conventions doc.
- W-63's headline "average γ" is pymatgen's RMS value, not a mean. That is most of the 1.84
  against 0.90 gap the engineers reported.

Checks run:
- All 12 `--selftest` runs pass, all six `workflow.yaml` files are `clean` under
  `.github/scripts/check_sanitized.py` (horus-runtime 0.12.0), and every `number` artifact has
  `min`/`max`/`step` with the default inside the range (checked with a script).
- READMEs follow the CONTRIBUTING template: first line `# W-NN · Title`, the five sections and no others,
  and a task count that matches the YAML.

## The engineer numbers

### W-63 mode γ from −20.19 to 2.91 on Si: not a bug
The three lowest values are the three acoustic modes at q = Γ. In
`results/gruneisen_files/gruneisen_doc.json` their frequencies are −2.7e-7, 1.8e-7 and 3.3e-7 THz,
and their γ are −3.21, −20.19 and −10.02. At Γ, γ = −(V/ω) dω/dV is 0/0, so these numbers are
numerical noise from phonopy.

Without q = Γ the range is −1.17 to 2.91:
- Negative γ: TA modes near the zone boundary (mean γ −0.89 and −0.52 for bands 0 and 1).
  Negative TA γ is the expected Si behaviour.
- Positive γ: optical modes, about 1.9 to 2.9.

The Γ modes barely affect the average: the RMS changes from 1.8440 to 1.8367 without them.
Finding m1 covers the reported range.

### W-63 average γ 1.844 against W-64 thermodynamic γ 0.90: different quantities
- 1.844 comes from `GruneisenParameter.average_gruneisen()` with its defaults (`squared=True`,
  `t=None`). It is the RMS, sqrt(Σ C_v γ² / Σ C_v), evaluated at the acoustic Debye temperature
  (403.6 K here). Squaring removes the sign, so the negative TA modes add to it instead of
  cancelling.
- The comparable number is the signed C_v-weighted mean: `average_gruneisen(t=300, squared=False)` = **1.11**
  (1.16 at Θ_D).
- W-64's γ(300 K) = 0.904 is phonopy QHA's α_V·B_T·V/C_V.

The remaining 1.11 against 0.90 gap comes from the method. W-63 takes ±1 % volume finite
differences at the static V0. W-64 fits a Vinet EOS to free energies over ±5 % linear strain
(±16 % volume) and evaluates it at V(300 K). Both pipelines match upstream. Finding M2 covers
the labelling.

A force-field observation, not a finding: in W-64 the top phonon frequency rises again from
10.17 THz at +3 % strain to 10.26 THz at +5 % (`phonon_volumes.csv`). MACE-MP-0 under large
tension is not monotonic, and the default ±5 % range takes it into the QHA fit.

### Bulk modulus about 75 GPa with MACE-MP-0: consistent across the pipelines
| Source | B (GPa) |
|---|---|
| W-60 EOS, Birch-Murnaghan / Vinet | 74.79 / 75.14 |
| W-61 elastic, K_VRH (C11 103.0, C12 60.6) | 74.70 |
| W-64 QHA static-lattice Vinet (`B_static_GPa`) | 75.19 |
| W-64 QHA B(300 K) | 74.48 |
| Wave-0 proof (±3 % statics, separate code path) | 74.49 |

The values agree within 0.7 GPa through four different code paths. The gap to the plan's "about 88
GPa" (PBE) comes from MACE-MP-0's known softening; C44 = 31 GPa and a top optical frequency of
11.2 THz (experiment: 15.5 THz) show it too. That is the force field, not the pipeline, and the
plan says not to tune it.

Also checked: W-62's C_v(1000 K) = 24.62 J/K/mol against 3R = 24.94, so `thermal.csv` is per formula
unit as the README says.

## Findings

Paths are relative to `workflows/materials/`.

### M1 (major) `w01-mlff-eos/scripts/eos.py:92-98`: the relaxed cell is left out of the EOS fit

**Problem.** Upstream fits the relaxed cell together with the strained cells. In
`CommonEosMaker.make` (`common/flows/eos.py:115`) the initial relax is appended to
`jobs["relax"]`, and the output loop (`:221`) collects energy and volume from every entry
in `jobs["relax"]`. So `PostProcessEosEnergy` fits `number_of_frames + 1` points. The upstream
minimum check (`:232`) counts that extra point as well.

`fit()` passes only the strained points. `initial_relax: {"E0", "V0"}` does not add the relaxed point,
because `PostProcessEosEnergy` fits only `job_types` (`relax`, `static`). So W-60 fits 6 points
where upstream fits 7. With an odd frame count, the zero strain is nudged off V0 (`strains()`,
copied from upstream), so V0 has no point at all.

W-64 includes the relaxed cell (7 volumes), so the two ports of the same EOS step disagree. The
cause is `docs/design/materials-conventions.md:298-299`, which says the optional `initial_relax` key
"adds the relaxed point". It does not, so correct that line too, or the fix worker will repeat
the mistake.

Measured on the engineer's Si run: Birch-Murnaghan B0 74.79 → 74.78 GPa and Vinet 75.14 → 75.11
GPa, so the effect is small. It is major because the change to the fitted data is unstated. The coordinator can
downgrade it knowing the effect is this small.

**Fix.**
- In `fit()`, add `init["V0"]` and `init["E0"]` to `vols` and `ens` before `pp.fit`, and mark that
  row in `eos_points.csv` (for example `linear_strain` 0 plus a `relaxed` column).
- Optionally lower the `number_of_frames` minimum to 3 (`workflow.yaml:95`, `eos.py:62`) to
  match upstream's `number_of_frames + 1 >= 4`.
- Fix conventions doc line 298.

### M2 (major) `w04-mlff-gruneisen/scripts/gruneisen.py:231`, `scripts/report.py:106`, `README.md:9,30`: the RMS γ is labelled "average"

**Problem.** `summary.json` `average_gruneisen` and the report headline "γ = 1.844 average" are
pymatgen's `average_gruneisen()` defaults: the squared (RMS), C_v-weighted value at the
acoustic Debye temperature. Upstream stores the same number under the same name
(`common/schemas/gruneisen.py:242`), so the port is faithful. As a headline, though, it misleads:
it is always positive, it hides the negative TA modes, and it is about 1.7 times the signed mean.
The engineers' own comparison with W-64 (1.844 against 0.90) shows how easily it is misread.

**Fix.**
- Keep `average_gruneisen` (the upstream field), and add
  `mean_gruneisen_300K = gp.average_gruneisen(t=300, squared=False)` (1.11 here) to `summary.json`.
- Show both in the report, with the RMS labelled "RMS γ (C_v-weighted, at Θ_D)" and the signed mean as
  the main number.
- Say "RMS γ" in README lines 9 and 30.

### m1 (minor) `w04-mlff-gruneisen/scripts/gruneisen.py:235-236`: `gamma_min`/`gamma_max` include the 0/0 values at Γ

**Problem.** The reported range −20.19 to 2.91 comes from the three acoustic modes at Γ
(ω about 1e-7 THz). The real range is −1.17 to 2.91. `report.py:44` already works around this for
the plot (99th-percentile axes), but the summary does not. The same rows are in `modes.csv`.

**Fix.** Compute the range over modes with `frequency > 0.1` THz, or skip bands 0 to 2 at q = Γ.
Write the Γ acoustic rows with an empty `gamma`, or mark them, in `modes.csv`.

### m2 (minor) `w01-mlff-eos/scripts/eos.py:37`, `README.md`: the initial relax uses fmax 0.1, and the README does not say so

**Problem.** `ForceFieldRelaxMaker(force_field_name=ff)` uses atomate2's default `fmax=0.1`
(`ase/utils.py:406`), as `ForceFieldEosMaker.from_force_field_name` does, so this is faithful.
The other five ports use 1e-5. With 0.1 the "relaxed" Si cell stops at V = 40.26 Å³, while the
EOS minimum is at 40.61 Å³ (0.9 % off). The report marks that point and the strain grid is centred
on it. After the M1 fix it also enters the fit, although the effect on B0 is 0.01 GPa.

**Fix.** Add one README line: "The initial relax uses atomate2's default force threshold (0.1 eV/Å)".
Optionally expose `fmax` like W-61 to W-63.

### m3 (minor) `w05-mlff-qha/scripts/qha.py:183`: `store_force_constants=True`, but upstream uses False

**Problem.** `ForceFieldQhaMaker.from_force_field_name` builds its `PhononMaker` with
`store_force_constants=False` (`forcefields/flows/qha.py:152`; the docstring says storing them makes the QHA
about 1.5 times slower). The conventions doc's "W-63 and W-64 must pass True" (`:335`) applies only to
W-63, which `phonopy.load`s the yaml. W-64 reads only the thermal data from `phonon_doc.json`.
Results are unchanged; the output is larger and the run is slower.

**Fix.** Pass `store_force_constants=False`, or state the choice in the README. Also correct
conventions doc line 335 to "W-63 must pass True".

### m4 (minor) `w05-mlff-qha/workflow.yaml:20`: the env block differs from the conventions doc

**Problem.** `MPLBACKEND: Agg` is the only difference from the shared env block. `report.py:25` already
calls `matplotlib.use("Agg")`, and W-62 and W-63 write the same atomate2/phonopy PDFs without the
variable (matplotlib falls back to Agg when there is no display).

**Fix.** Remove the line. If the `qha` task really needs it, add it to all five phonopy-plotting
workflows and to the conventions doc.

### m5 (minor) `w01-mlff-eos/workflow.yaml:37-41`: `_env_gpu` drops the thread caps

**Problem.** YAML `<<:` merges only the top level, so `env: {UV_TORCH_BACKEND: auto}`
replaces the whole `env` map. `OMP_NUM_THREADS`, `MKL_NUM_THREADS` and `OPENBLAS_NUM_THREADS`
are lost on the GPU executor. W-60 is also the only one of the six that defines a GPU executor;
the others only describe it in a comment.

**Fix.** Repeat the three thread variables under `_env_gpu.env`, or drop `_env_gpu` and use the
comment the other five use.

### m6 (minor) `prefer_90_degrees` is built three different ways

**Problem.** The same atomate2 knob appears as:
- W-62 `w03-mlff-phonons/workflow.yaml:83-89`: `kind: boolean`, "Prefer right-angle supercell".
- W-63 `w04-mlff-gruneisen/workflow.yaml:95-101`: `choice`, "Supercell angles", labels Any angles / Prefer right angles.
- W-64 `w05-mlff-qha/workflow.yaml:97-103`: `choice`, "Prefer right-angle supercell", labels Any angles / Right angles.

The README defaults read "off", "any angles" and "false" (`w03…/README.md:37`,
`w04…/README.md:42`, `w05…/README.md:41`).

**Fix.** Use one artifact block (one kind, one name, the same labels) in all three, and the same
README row.

### m7 (minor) `fmax` names and ranges differ

**Problem.**
- Names: "Force threshold (eV/Å)" in W-61 (`w02…/workflow.yaml:65`) and W-67 (`w08…/workflow.yaml:65`);
  "Relax force threshold (eV/Å)" in W-62 (`w03…:66`) and W-63 (`w04…:67`).
- Minimum: 1e-6 in W-61, 1e-3 in W-67. In W-62 and W-63 it equals the default (1e-5), so a user
  cannot tighten it.

**Fix.** Use one name ("Force threshold (eV/Å)") and a minimum of 1e-6 wherever the default is 1e-5.

### m8 (minor) The EOS strain grid has different parameters in W-60 and W-64

**Problem.** Both ports set the same `CommonEosMaker` fields, `linear_strain` and `number_of_frames`:
- W-60 (`w01…/workflow.yaml:69-97`): `strain_min`/`strain_max` ("Minimum/Maximum linear
  strain") and `number_of_frames` named "Volumes".
- W-64 (`w05…/workflow.yaml:67-85`): one symmetric `max_strain` ("Maximum linear strain") and
  `number_of_frames` named "Strained volumes".

**Fix.** Use the same ids and names in both, for example `max_strain` plus `number_of_frames`
"Strained volumes". Keep W-60's asymmetric pair only if there is a reason, and state it.

### m9 (minor) Text that repeats the name

**Problem.**
- `w02-mlff-elastic/workflow.yaml:66`: the description "Force threshold for both relaxations." mostly repeats the name.
- README parameter rows that only restate the id: `structure` "Input structure"
  (`w01…:33`, `w02…:34`, `w03…:33`, `w04…:37`, `w05…:36`), `structures` "Structures to
  screen" (`w08…:32`), `displacement` "Atomic displacement (Å)" (`w03…:38`, `w04…:43`).

**Fix.**
- W-61: drop the description, or keep only "Both relaxations."
- README: give the accepted formats or the unit only where the id does not already say it (for
  example `structure`: "CIF, POSCAR or pymatgen JSON").

### m10 (minor) Report task, map item and executor naming

**Problem.**
- Report task names: "EOS report" (W-60), "Elastic report" (W-61), "Screen report" (W-67), but plain
  "Report" in W-62, W-63 and W-64 (`w03…:197`, `w04…:239`, `w05…:274`).
- Map item separators: W-63 uses `ground-d000`, W-64 uses `v00_d000`.
- Report executors: the report runs in a stdlib `shell` executor in three workflows and in the
  science env in the other three. matplotlib justifies the science env; the naming has no reason.

**Fix.** Name the report "<Topic> report" in all six (for example "Phonons report", "Grüneisen report",
"QHA report"), and use one separator for `<volume><sep>d<index>` items.

## Verified, no finding

| W | Step | Upstream (0.1.8) | Port |
|---|---|---|---|
| W-60 | relax / fixed-volume relax | `ForceFieldRelaxMaker()` / `(relax_cell=False)` | same |
| W-60 | strains | `linspace(-0.05, 0.05, 6)`, zero nudged, `apply_strain_to_structure` | same |
| W-60 | fit | `PostProcessEosEnergy`, 5 models | same models; data set: M1 |
| W-61 | both relaxes | `_DEFAULT_RELAX_KWARGS`: fmax 1e-5, `fix_symmetry=True` | same |
| W-61 | deformations | `generate_elastic_deformations(order=2, sym_reduce=True, symprec=0.1)`, magnitudes `linspace(-0.01, 0.01, 5)` | same |
| W-61 | fit | `fit_elastic_tensor(..., equilibrium_stress=bulk stress, stress_sign_factor=1.0)`, finite differences | same |
| W-62 | relax + static | fmax 1e-5; `ForceFieldStaticMaker` on the relaxed cell for `total_dft_energy` | same |
| W-62 | displacements / postprocess | displacement 0.01, `PHONON_SYMPREC` 1e-3, seekpath, `code="forcefields"`, `phonon_doc_schema="atomate2"`, `create_thermal_displacements=False`, `store_force_constants=True`, `allow_orthorhombic=False` | same; `min_length` 10 and `prefer_90_degrees` off are stated |
| W-63 | relaxes | bulk fmax 1e-5; plus/minus `relax_cell=False`, fmax 1e-5; `shrink_expand_structure(perc_vol=0.01)` | same |
| W-63 | phonons | `PhononMaker(bulk_relax_maker=None, static_energy_maker=None)`, space-group check at 1e-3, per-volume yaml file names | same; one shared supercell matrix is stated (phonopy needs it to be commensurate) |
| W-63 | γ | `compute_gruneisen_param(mesh=7000, kpath "seekpath", symprec 1e-3)` | same |
| W-64 | relaxes | initial + `relax_cell=False`, `steps=5000`, fmax 1e-5 | same |
| W-64 | volumes / supercell | relaxed + 6 strained (7 volumes); `get_supercell_size` from the relaxed cell | same |
| W-64 | QHA | per-volume static energy, `calc_thermo_data` defaults, `analyze_free_energy(t_max=None, pressure=None, eos_type="vinet")` | same; `store_force_constants`: m3 |
| W-67 | relax + static | `ForceFieldRelaxMaker` (FIRE, `FrechetCellFilter`, fmax 0.1, 500 steps) then `ForceFieldStaticMaker` | same defaults; the hull uses raw energies, as stated |

Every workflow builds its makers with the chosen `force_field_name` (never the CHGNet inner-maker
default), calls jobs through `.original`, and touches the force field in a single task before
the map. W-67 relaxes its references first for the same reason.

# Correctness review: materials workflows W-60 to W-64 and W-67

Scope: `321484a..HEAD`, the workflows `w01-mlff-eos`, `w02-mlff-elastic`,
`w03-mlff-phonons`, `w04-mlff-gruneisen`, `w05-mlff-qha` and
`w08-mlff-relax-screen`. I compared them with the atomate2 0.1.8 source in the
workflows' own uv env, horus-runtime 0.12 (`horus_builtin`), and
`docs/design/materials-conventions.md`.

What I ran (no full workflow and no force-field run):

- `check_sanitized.py` on all six `workflow.yaml` files: all `clean`.
- `--selftest` of `eos.py`, `elastic.py`, `phonons.py`, `qha.py` and `screen.py`:
  all OK. I ran the `gruneisen.py` EMT fixture on its own, with mesh 1000 and with mesh 1331.
- A wiring script over the six YAML files checked these things. Every edge
  connects an existing output to an existing input, and the source path equals the
  target path with the same kind. Every input has an edge and is used in `args`,
  and every `${...}` in `args` is declared. Every root artifact is used. No
  problems were found, apart from the expected ones: map `over` inputs are used
  through `${item}`, and `elastic_doc` is a final output.
- A two-run toy Horus workflow (shell only) to see what happens to a task's
  output folder when the task runs again (finding 1).
- Smoke-run logs in the sibling worktrees, to see the arguments the YAML really
  passes: `materials-w05-mlff-qha/.../logs/volumes.log` and
  `materials-w02-mlff-elastic/.../logs/deform.log`.

## Counts

| Severity | Count |
|---|---|
| blocker | 0 |
| major | 3 |
| minor | 6 |

None of the findings breaks a first run with the default inputs. Findings 1 and 2
show up after a rerun with changed inputs, or with an input that is harder to relax.

## Major

### 1. Old files in a producer's output folder become map items again on a rerun

- **Where**:
  - `w01-mlff-eos/scripts/eos.py:67`
  - `w02-mlff-elastic/scripts/elastic.py:61`
  - `w03-mlff-phonons/scripts/phonons.py:66`
  - `w04-mlff-gruneisen/scripts/gruneisen.py:69`
  - `w05-mlff-qha/scripts/qha.py:112`
  - `w08-mlff-relax-screen/scripts/screen.py:104`
- **Problem**:
  - Each producer that feeds a `horus_map` writes into its folder output with
    `mkdir(exist_ok=True)` and never empties the folder first.
  - Horus does not empty it either. `HorusTask._reset()` deletes the outputs, but
    only `HorusWorkflow._reset()` calls it (`horus_builtin/workflow/horus_workflow.py:208`),
    and a normal `horus run` does not.
  - The map removes old *slots* from its own output (`map.py:760-765`). Here, though,
    the old files are in the map's *input* folder, so they are mapped again.
- **Evidence**:
  - A toy task wrote `f1..f$N` into `out/`.
  - Run 1 used N=3. Run 2 used N=2, and the log shows `Task Gen started ... completed`.
  - After run 2, `out/` held `f1 f2 f3`.
- **Effect per workflow**:
  - w01: reduce `number_of_frames` from 8 to 6, and `v06.json` and `v07.json`
    from the old strain grid stay in `strained/`. They are relaxed again and
    `fit` adds them to the EOS fit. This is silent.
  - w02: change the input structure or `n_strains` so that there are fewer
    deformations. The extra `dNN.json` files still hold the cell deformed from the
    **old** relaxed structure. `fit` puts their stresses into the Cij fit
    without any error, so the tensor is wrong.
  - w08: remove a structure from `structures/`, and its staged JSON stays in
    `library/`. It is relaxed and placed on the hull. This is silent.
  - w03 and w04: fewer displacements, for example after a change to `min_length`
    or the structure. `load_forces` stops the postprocess with
    `expected displacements 0..n-1`, but only after the map has computed the
    extra supercells. The run cannot finish until someone resets it.
  - w05: with fewer frames, the old `vNN_d*.json` labels are computed again in
    the map, which wastes work. Then `load_forces` skips them because it filters
    by label. If a label has fewer displacements, it fails the same way as w03.
- **Fix**: in each producer above, empty the folder before writing:
  `shutil.rmtree(a.out, ignore_errors=True)` followed by
  `a.out.mkdir(parents=True)`. In `screen.py` the folder is `a.out_library`.
  Add one selftest assert: run the producer twice with fewer items the second
  time, and check the file count.

### 2. A relax that does not converge is used as if it were done

- **Where**:
  - `w01-mlff-eos/scripts/eos.py:37-38` (initial relax) and `:78-79` (fixed-volume relax)
  - `w02-mlff-elastic/scripts/elastic.py:37-38`, which only prints a warning
  - `w03-mlff-phonons/scripts/phonons.py:46-47`
  - `w04-mlff-gruneisen/scripts/gruneisen.py:48-49` and the plus/minus relaxes at `:90-94`
  - `w05-mlff-qha/scripts/qha.py:56-57` and `:91-93`
- **Problem**:
  - `ForceFieldRelaxMaker.make` does not raise when the optimizer runs out of
    steps. `ase/utils.py:470,645` stores `converged`, and `ase/schemas.py:586` sets
    `state=FAILED`. The doc then comes back as usual with
    `is_force_converged=False`.
  - No script stops on that value. w02 prints a warning. The others do not look
    at it at all.
  - The phonon ports (w03, w04) relax to fmax 1e-5 with atomate2's default of
    500 steps, so this can happen on larger or softer cells.
  - The structure that has not finished relaxing then goes on to the displacements:
    - The phonons show imaginary modes, or they are left out of the QHA, and
      nothing says why.
    - For w02, the equilibrium stress is not zero.
- **Fix**: after each `.original(...)` relax, add
  `if not doc.is_force_converged: raise SystemExit(f"relax did not reach fmax={fmax} in {maker.steps} steps")`.
  Also write `converged` into the step's JSON, so that the report can show it.
  An alternative is to expose `steps` as a parameter, as w08 does.

### 3. w01 leaves the relaxed equilibrium point out of the EOS fit

- **Where**: `w01-mlff-eos/scripts/eos.py:92-99`.
- **Problem**:
  - atomate2's `CommonEosMaker.make` appends the initial relax to `jobs["relax"]`
    (`common/flows/eos.py:115`). It then collects energy and volume from every
    job in that list (`:220-228`), so the fit gets N+1 points, one of them at V0.
    The check at `:233` counts the points the same way.
  - The zero-strain nudge in `strains()` exists only because that point is already
    in the fit.
  - The port passes `initial_relax` to `PostProcessEosEnergy.fit`. But
    `PostProcessEosEnergy.eval` (`common/jobs/eos.py:175-184`) fits only
    `results["relax"]["volume"/"energy"]`. `initial_relax` is stored and never used.
  - Effect: the default run fits 6 points instead of atomate2's 7, and the point
    nearest the minimum is missing.
    - With an odd frame count, the nudge moves the only point near V0 away from
      it, and nothing replaces it.
    - The report draws the relaxed (V0, E0) marker as if it were part of the fit.
  - W-64 does this correctly: `qha.py:93` adds `(0.0, s0)`.
- **Root cause**: `materials-conventions.md` §6 W-60 says that `initial_relax`
  "adds the relaxed point". That is not true for 0.1.8.
- **Fix**:
  - Add `init["V0"], init["E0"]` to `vols`/`ens` before sorting and fitting, and
    give the point `linear_strain` 0 in `eos_points.csv`.
  - Update the selftest: `n_points == 7`, and 7 rows in `p.csv`.
  - Update the README's point count.
  - Correct the sentence in `materials-conventions.md` §6.

## Minor

### 4. w04 `gamma_min` and `gamma_max` show the noise of the acoustic modes at Γ

- **Where**: `w04-mlff-gruneisen/scripts/gruneisen.py:235-236`.
- **Problem**:
  - phonopy computes γ as `-<e|dD|e> / (2 ω² dV/V)` (`phonopy/gruneisen/core.py:109`).
    At Γ the three acoustic ω² are about 0, so γ there is numerical noise.
  - The default `mesh: 7000` gives a 15×15×15 mesh for the Si example
    (`Kpoints.automatic_density`, checked). That mesh is odd, so it contains Γ.
  - The selftest uses 1000, which gives 10×10×10 on Cu with no Γ, so it never
    covers this case.
- **Evidence**: the EMT fixture with `mesh=1331` printed `gamma_min -94.60` and
  `gamma_max 18.49`. Both come from the three q=(0,0,0) rows in `modes.csv`. With
  1000 the values were 0.55 and 2.57. `average_gruneisen` is not affected, because
  pymatgen weights by Cv, and Cv is 0 at ω=0.
- **Fix**: compute min and max only over modes with `frequency > 0.1 THz`, or
  leave out q=Γ. Add a selftest case that uses an odd mesh.
  - `report.py:45,71` already clips its plots with the 99th percentile.
  - If ω is exactly 0, γ becomes `inf` or `nan`. `np.percentile` then returns
    `nan`, and `set_ylim(nan)` raises an error. The same filter prevents that.

### 5. w05 `--frames` is parsed with `type=int`, unlike W-60 and W-67

- **Where**: `w05-mlff-qha/scripts/qha.py:344`.
- **Problem**:
  - `NumberArtifact.value` is `int | float`, and `substitution.py:48-57` passes the
    stored value through as written.
  - The default `6` therefore arrives as `"6"`, and the smoke run worked (7 volumes
    in `volumes.log`).
  - If the editor stores the value as a float (`6.0`), argparse fails with
    `invalid int value: '6.0'`, and the QHA stops before any relax.
  - `eos.py:189` and `screen.py:220` already guard against this case.
- **Fix**: `type=lambda v: int(float(v))`.

### 6. w05 `F_vib_300K_kJ_mol` falls back to the 0 K value without saying so

- **Where**: `w05-mlff-qha/scripts/qha.py:191`.
- **Problem**: `i300 = t.index(300) if 300 in t else 0` writes the zero-point
  free energy under a column named 300 K whenever the temperature grid has no
  300. W-62 (`phonons.py:142,158`) leaves the value out in that case.
- **Fix**: write an empty cell when 300 K is not in the grid.

### 7. No guard against non-finite or out-of-range fit results

- **Where**: `w01-mlff-eos/scripts/eos.py:100-104` and `w05-mlff-qha/scripts/qha.py:226-241`.
- **Problem**:
  - w01 checks only whether the Birch-Murnaghan fit raised. A fit that converges
    to a negative B0, or to a V0 outside the sampled range, goes into `eos.json`
    and the report. This can happen with noisy energies or a one-sided strain
    range such as `strain_min=-0.2, strain_max=0`.
  - w05 writes the phonopy QHA columns with `round(float(v), 6)`. That writes `nan`
    with no error. The selftest checks `isfinite` only for `B_GPa`.
- **Fix**:
  - w01: stop with `SystemExit` unless `B0 > 0`, all values are finite, and
    `min(vols) <= V0 <= max(vols)`.
  - w05: stop with `SystemExit` unless every value in `cols` is finite.

### 8. w08 keeps relaxes that did not converge in the hull without a flag

- **Where**: `w08-mlff-relax-screen/scripts/screen.py:129-141` (hull) and `:52`
  (record).
- **Problem**:
  - The `converged` column is filled in, but the hull, the `stable` list and the
    report treat an unconverged entry like any other.
  - If an elemental reference does not converge, every formation energy changes.
- **Fix**: if a reference has not converged, stop with `SystemExit`. Keep
  unconverged library entries, and list them as `unconverged` in `hull.json`,
  so that the report can flag them.

### 9. w01 `_env_gpu` drops the thread settings

- **Where**: `w01-mlff-eos/workflow.yaml:37-41`.
- **Problem**:
  - `<<: *env` followed by a new `env:` mapping replaces the whole `env` block, so
    `OMP_NUM_THREADS`, `MKL_NUM_THREADS` and `OPENBLAS_NUM_THREADS` are lost.
  - No task uses the anchor today, but the comment at `:29` tells users to use it.
- **Fix**: repeat the three thread variables under `_env_gpu.env`.

## Checked and correct

- **Units**:
  - Elastic:
    - The force-field stress is in kBar with the VASP sign (`ase/schemas.py:54`).
    - `fit_elastic_tensor` applies `-0.1` to the strain stresses and to the
      equilibrium stress (`common/schemas/elastic.py:216,219`).
    - `stress_sign_factor=1.0` matches atomate2.
    - `y_mod` is in Pa, and the script divides by 1e9.
  - EOS: `b0 GPa` comes from pymatgen.
  - QHA:
    - `PhonopyQHA.bulk_modulus` is in eV/Å³, and the script multiplies by
      `EVAngstromToGPa`. The selftest checks that B(0 K) / B_static is in (0.9, 1).
    - `bulk_modulus_temperature` is already in GPa.
  - Phonon free energy, entropy and Cv are per formula unit in J/mol
    (`common/schemas/phonons.py:380-400`). The `/1000` to kJ/mol and the column
    labels are right.
  - Frequencies are in THz.
- **Wiring**: all edges, paths, kinds and `${}` references are consistent (see the
  wiring script above).
  - Inline number inputs without a `value` get the root value through their edge.
    The smoke-run logs confirm it: w05 used strains ±0.05 with 6 frames, and w02
    wrote 6 deformations.
- **Map item names**: they contain no dots and are zero-padded, so name order is
  phonopy order. `load_forces` in w03, w04 and w05 checks that the indices are
  exactly 0..n-1.
- **Settings that match atomate2 0.1.8**:
  - Symmetry and displacements: `PHONON_SYMPREC` 1e-3, and the Grüneisen
    space-group check uses the same symprec as `GruneisenMaker`.
  - QHA relaxes: `steps=5000` and fmax 1e-5 for both, with `relax_cell=False`
    for the EOS relax (`forcefields/flows/qha.py:126-146`).
  - Grüneisen fixed-volume relax: `relax_cell=False`, fmax 1e-5
    (`forcefields/flows/gruneisen.py:71-75`).
  - Elastic relaxes: `fix_symmetry=True`, fmax 1e-5.
  - Elastic strains: `linspace(-0.01, 0.01, 5)`, with zero removed by atomate2.
- **Boolean and choice parameters**:
  - `prefer_90_degrees` and `ignore_imaginary_modes` are passed as `"true"` or
    `"false"` (`substitution.py:55-56`) and parsed by comparing the lowercase
    string.
  - The QHA labels "Leave out" and "Keep" match atomate2's
    `ignore_imaginary_modes` meaning.

Out of scope for correctness: some task descriptions repeat the task name, for
example w01 `eos_relax` and w08 `relax`.

# Materials conventions (Wave 0)

Shared facts for the 8 atomate2 ports under `workflows/materials/`. Read this
with `docs/plans/materials-atomate2.md`. Everything here was run on
2026-12-04 on the shared host (Linux x86_64, 16 cores, no GPU, uv 0.11.25).
The proof workflow is in `docs/design/materials-proof/`.

## 1. horus-runtime

- Newest on PyPI: `horus-runtime 0.12.0` (2026-11-20), `horus-environments 0.1.8`.
  horus-runtime needs Python >= 3.13.
- `pyproject.toml` for each workflow (this is the Horus env, not the science env):

  ```toml
  [project]
  name = "wNN-mlff-..."
  version = "0.1.0"
  requires-python = ">=3.13"
  dependencies = [
    "horus-environments>=0.1.8",
    "horus-runtime>=0.12.0",
  ]
  ```

- Sanitize passes under 0.12.0 on the existing reference workflows:

  ```
  $ uv run horus sanitize ../../../workflows/chemistry/w01-uma-nitro-md/workflow.yaml
  No root inputs to promote.
  $ uv run python ../../../.github/scripts/check_sanitized.py <w01> <w04-cmd>
  clean ../../../workflows/chemistry/w01-uma-nitro-md/workflow.yaml
  clean ../../../workflows/drug-discovery/w04-cmd/workflow.yaml
  ```

- CI (`.github/workflows/sanitize-check.yml`) runs `check_sanitized.py`, not
  bare `horus sanitize`. Run the same before a PR:
  `uv run python ../../../.github/scripts/check_sanitized.py workflow.yaml`.
  Bare `horus sanitize` writes `workflow.sanitized.yaml` next to the file; do
  not commit it.

## 2. horus_map (from `horus_builtin/workflow/map.py` in 0.12.0)

```yaml
- kind: horus_map
  id: static
  over:
    input_id: strained_in   # one of this task's own inputs; must be a folder
    as: item                # ${item} = this clone's file or subfolder
  slot_names: item          # optional; default "index"
  max_concurrency: 2        # optional; default None = cap of 8; 0 = no cap
  on_item_failure: fail     # or "drop" (only for independent items)
  inputs:
    - {id: strained_in, kind: folder, path: strained/}
    - *force_field          # other inputs are shared by every clone
  outputs:                  # exactly one output, and it must be a folder
    - {id: statics, kind: folder, path: statics/}
  runtime:
    kind: python_script
    script: scripts/ff.py
    args: static --structure ${item} --ff ${force_field} --out ${statics}
```

- Items: one per direct child of the `over` folder, sorted by name. A child
  file comes in as a `file` artifact, a child dir as a `folder` artifact, at its
  path on the target (no copy). Every child is an item: keep settings files
  out of the mapped folder (write them as a separate output of the producer).
- Output: each clone gets its own slot dir, and `${<output id>}` in the clone
  is that dir (`statics/v0/`, `statics/v1/`, ...). Write files into it.
- Slot names: `index` gives zero-padded indices (`0`, `1`, ... or `00`, `01`,
  ...), so name order = item order. `item` uses the file name up to its
  first dot (`v0.json` -> `v0`, `s1.fastq.gz` -> `s1`; `e-0.02.json` -> `e-0`,
  so no dots in item names). Names must match `[A-Za-z0-9][A-Za-z0-9._-]{0,63}`
  and be unique, else it falls back to indices with a warning.
- A map over another map's output keeps that map's slot names. `chain: true`
  starts each item as soon as its upstream slot is ready (see w04-cmd).
- Downstream: a normal task takes the map output as a `folder` input with the
  same path and reads `statics/*/<file>`. Proof `fit` task:
  `sorted(loadfn(p) for p in statics.glob("*/static.json"))`.
- `on_item_failure: drop` removes the failed slot and completes the map
  unless every item failed. `drop_exit_codes: [N]` drops items that exit
  with N, without retries.
- Each clone is a full task run: env check, Python start, torch import, model
  load. That is 8 to 10 s per clone here, so do not map over items that take
  under a second.

## 3. Executor env (CPU)

Copy this block. `environment_dir` makes all tasks and map clones share one
env (clones resolve `../../` to the same target root; checked in the proof
run).

```yaml
_env: &env
  kind: uv_python_environment
  environment_dir: "../../.horus_uv_env_wNN"
  python: "3.12"
  env:
    UV_TORCH_BACKEND: cpu   # CPU torch wheels; env applies to the install too
    OMP_NUM_THREADS: "4"
    MKL_NUM_THREADS: "4"
    OPENBLAS_NUM_THREADS: "4"
  requirements:
    - "atomate2[phonons,ase,approxneb]==0.1.8"
    - "mace-torch==0.3.17"
    - "chgnet==0.4.2"
    - "matgl==4.0.3"
```

Add only what your workflow needs (W-65: `"packmol==100.4.0"`).

Resolved (141 packages): torch 2.15.0+cpu, e3nn 0.4.4, phonopy 4.13.0,
pymatgen 2026.10.24, pymatgen-core 2026.12.3, ase 3.30.0, jobflow 0.4.0,
numpy 2.5.5, torch-geometric 2.8.1, pymatgen-analysis-diffusion 2026.9.23.

Measured in the proof run (`horus run`, empty uv cache):

```
11:57:48.906 Installing 4 Python requirement(s) into .../.horus_uv_env_materials_proof
11:57:51.165 Resolved 141 packages in 2.17s
11:58:02.828 Prepared 140 packages in 11.66s
11:58:03.009 Installed 141 packages in 180ms
$ .horus_uv_env_materials_proof/bin/python -c "import torch; print(torch.__version__, torch.cuda.is_available())"
2.15.0+cpu False
$ du -sh .horus_uv_env_materials_proof
1.6G
```

So about 14 s cold on this network, 1.6 GB on disk, 1.5 GB of uv cache.
No CUDA libraries (the only `nvidia` package is the small `nvidia-ml-py3`).

Notes:
- The executor reruns `uv pip install <requirements>` on every task (under a
  flock). Changing a pin updates the env on the next run. Removing a package
  does not uninstall it; delete `horus_workflow_results/.horus_uv_env_wNN` then.
- Two envs per workflow: the `pyproject.toml` one (Python 3.13, horus) and
  this executor env (Python 3.12, science). They do not mix.
- `UV_TORCH_BACKEND` needs a uv that knows `--torch-backend` (0.11.25 here).
  Not tested with an older uv on a target.
- uv reads config files from the task working dir upward. A config with
  `exclude-newer` (for example `exclude-newer = "2 days"`) blocks
  `atomate2==0.1.8`, which was published on 2026-12-03:
  `atomate2 was filtered by exclude-newer ... v0.1.8, was published at
  2026-12-03T14:50:43Z`. The repo has no such config. I hit it only from a
  stray `/tmp/claude-1000/pyproject.toml` when working under `/tmp`.
- `python_script` runs the env's `bin/python` without activating the env,
  so the env's `bin/` is not on `PATH`. Tools installed as wheels (packmol)
  need `os.environ["PATH"] = os.path.dirname(sys.executable) + os.pathsep + os.environ["PATH"]`
  in the script.
- e3nn conflict: `mace-torch==0.3.17` pins `e3nn==0.4.4`. SevenNet 0.13.0,
  MatterSim, Nequip 0.19.2 and fairchem-core need `e3nn>=0.5` and cannot be
  in the same env (`uv pip install --dry-run` reports no solution for each).
- GPU: a `_gpu` resources anchor alone does nothing with this env. It needs
  its own executor block with `UV_TORCH_BACKEND: auto` (or `cu128`) and a
  different `environment_dir`, so the CPU and CUDA envs never share a dir.

## 4. Force fields

Each row is `ForceFieldStaticMaker(force_field_name=X)` on 8-atom Si, CPU, 4 threads,
run with `run_locally` on one Job and an empty `HOME` (so downloads show):

| `force_field` | Result | E/atom (eV) | Weights | First use |
|---|---|---|---|---|
| MACE-MP-0 (default) | works | -5.3411 | github.com/ACEsuit/mace-mp releases `mace_mp_0/2023-12-03-mace-128-L1_epoch-199.model`, 44 MB, MIT (mace docstring) | download to `~/.cache/mace` |
| MACE-MPA-0 | works | -5.4124 | same releases, `mace_mpa_0/mace-mpa-0-medium.model`, 79 MB, MIT | download |
| MACE-MP-0b3 | works | -5.3809 | same releases, `mace_mp_0b3/mace-mp-0b3-medium.model`, 79 MB, MIT | download |
| CHGNet | works | -5.3122 | CHGNet 0.3.0 (MPtrj), bundled in the `chgnet` wheel, BSD | none (offline) |
| MatPES-PBE | works | -5.3608 | HF `materialyze/TensorNet-PES-MatPES-PBE-2025.2`, 3.3 MB, not gated, no licence tag on the card (matgl is BSD-3) | download to `~/.cache/matgl` |
| MatPES-r2SCAN | works | -8.6559 | HF `materialyze/TensorNet-PES-MatPES-r2SCAN-2025.2`, 3.3 MB, same | download |
| M3GNet | broken, exclude | -4.4391 | HF `materialyze/M3GNet-PES-MatPES-PBE-2025.2` | download |
| SevenNet, MatterSim, Nequip, FAIRChem | not installable with MACE | | | |
| GAP, NEP, DeepMD, Allegro | need a user model file | | | |
| UPET | installs (downgrades torch to 2.14.1), not tested | | | |

M3GNet evidence: energy per atom changes across equivalent cells and forces
are non-zero on perfect diamond, where symmetry makes them zero:

```
M3GNet 2 -4.4103 fmax 0.0768
M3GNet 8 -4.4561 fmax 0.2185
M3GNet 54 -4.439 fmax 0.6504
MatPES-PBE 54 -5.3608 fmax 0.0
MACE-MP-0 54 -5.3411 fmax 0.0
```

The `choice` block (same as the proof):

```yaml
- &force_field
  id: force_field
  name: Force field
  kind: choice
  path: params/force_field.json
  value: MACE-MP-0
  options:
    - {value: MACE-MP-0, label: MACE-MP-0 (medium)}
    - {value: MACE-MPA-0, label: MACE-MPA-0 (medium)}
    - {value: MACE-MP-0b3, label: MACE-MP-0b3 (medium)}
    - {value: CHGNet, label: CHGNet 0.3.0}
    - {value: MatPES-PBE, label: TensorNet MatPES-PBE}
    - {value: MatPES-r2SCAN, label: TensorNet MatPES-r2SCAN}
```

Rules:
- Always build the calculator through a Maker (`ForceFieldRelaxMaker`,
  `ForceFieldStaticMaker`, `ForceFieldMDMaker`) with `force_field_name=`.
  A bare `ase_calculator(MLFF(x))` skips atomate2's default kwargs
  (`_DEFAULT_CALCULATOR_KWARGS`, merged only in `ForceFieldMixin.__post_init__`).
  All three MACE names then load MACE-MPA-0: they all gave -5.4124 eV/atom.
- The atomate2 flow makers default their inner makers to CHGNet
  (`PhononMaker`, `GruneisenMaker`, `CHGNetQhaMaker`). Build every inner maker
  with the chosen `force_field_name` yourself.
- CHGNet loads from the legacy `chgnet` package (0.3.0 MPtrj weights), not the
  MatPES CHGNet named in atomate2's warning. Say so in the README.
- Weights download on first use into `$HOME/.cache`. Make the first task of
  the DAG (a single relax) touch the force field, so map clones do not all
  download the same file at once. W-67 starts with a map: add a small warm-up
  task, or relax the elemental references first.

## 5. Calling one atomate2 job in a task

Pattern used by the proof (`docs/design/materials-proof/scripts/ff.py`):

```python
from atomate2.forcefields.jobs import ForceFieldRelaxMaker
maker = ForceFieldRelaxMaker(force_field_name=ff, relax_kwargs={"fmax": 1e-3})
doc = maker.make.original(maker, structure)   # ForceFieldTaskDocument, no jobflow
doc.output.structure, doc.output.energy, doc.output.stress, doc.output.forces
```

- `.original` is the undecorated function that jobflow's `@job` keeps
  (`jobflow/core/job.py:244`). It works for Maker methods
  (`maker.make.original(maker, ...)`) and plain jobs
  (`generate_elastic_deformations.original(structure, ...)`). It needs no
  store or run folder. Equivalent fallback:
  `run_locally(job, create_folders=False, ensure_success=True, log=False)[job.uuid][1].output`.
  Both gave the same Si lattice (a = 3.8577 Å, MACE-MP-0).
- A job that returns `Response(output=...)` gives a `Response` from
  `.original`; read its `.output` (for example `shrink_expand_structure`).
- Never `.original` a job that returns `Response(replace=...)` (the
  `run_*` jobs, listed in section 6). Those are the steps the map replaces.
- Maker jobs write `final_atoms_object.xyz` and similar files into the cwd.
  The task working dir is fine for that.
- Structures between tasks: pymatgen JSON. `structure.to(filename="x.json")`,
  `Structure.from_file("x.json")`. It round-trips exactly (asserted) and keeps
  site properties (`selective_dynamics`, `magmom`). Root inputs accept CIF or
  POSCAR through `Structure.from_file`.
- Other data: `monty.serialization.dumpfn` / `loadfn`. Plain `json.dumps`
  fails on numpy float32 (CHGNet output:
  `TypeError: Object of type float32 is not JSON serializable`).
- `selective_dynamics` becomes an ASE `FixAtoms` constraint
  (`AseAtomsAdaptor.get_atoms` -> `[FixAtoms(indices=[0])]`), so ApproxNEB
  image relaxes keep their fixed sites.

### Proof run

`docs/design/materials-proof/`: relax -> strains -> [map] static per volume
-> EOS fit (Si, MACE-MP-0, 5 volumes ±3 %).

```
$ flock /tmp/pantheon-materials-run.lock uv run horus run workflow.yaml --no-tui
relaxed Si2 V=40.588 E=-10.68408 eV
Task Relax completed in 41.91 seconds.            # includes the cold env build
Task Strained volumes completed in 4.59 seconds.
static V=38.789 E=-10.66350 torch_threads=4
Task Static per volume[v1] completed in 8.15 seconds.
... (v0..v4, max_concurrency 2)
Task Static per volume completed in 26.27 seconds.
{"n_points": 5, "V0_A3": 40.597, "E0_eV": -10.684, "B0_GPa": 74.49, "B1": 5.12}
Workflow Materials conventions proof completed in 76.90 seconds.

# second run
Skipping task Relax. Already complete.
Skipping task Strained volumes. Already complete.
Skipping task Static per volume. Already complete.
Skipping task EOS fit. Already complete.
Workflow Materials conventions proof completed in 0.04 seconds.
```

`skip_if_complete` defaults to true (`horus_runtime/core/task/base.py:317`).
`ff.py --selftest` fits a synthetic Birch-Murnaghan curve (V0 = 27, B0 = 96.1 GPa)
without a force field.

## 6. atomate2 0.1.8 functions per DAG step

Paths are under `atomate2/`. "R" means the job returns `Response(replace=...)`,
so it is a fan-out: do not call it, map over its inner maker instead.

### W-60 EOS (`forcefields/flows/eos.py:20` `ForceFieldEosMaker`, base `common/flows/eos.py:24`)
- relax: `ForceFieldRelaxMaker` (`forcefields/jobs.py:77`), `relax_cell=True`.
- make_volumes: `_apply_strain_to_structure(structure, deformations)`
  (`common/jobs/eos.py:390`); defaults `linear_strain=(-0.05, 0.05)`,
  `number_of_frames=6`, deformations `eye(3) * (1 + eps)`. The flow nudges an
  exact 0 strain when the relaxed point is included (`common/flows/eos.py:136`).
- [map] `ForceFieldRelaxMaker(relax_cell=False)` per volume (the EOS relax
  maker, `forcefields/flows/eos.py:55`).
- fit: `PostProcessEosEnergy().fit({"relax": {"energy": [...], "volume": [...]}})`
  (`common/jobs/eos.py:72`, `:133`), needs >= 4 points; read
  `results["relax"]["EOS"][name]` with `v0`, `b0 GPa`, `b1`. The flow appends
  the initial relax to `jobs["relax"]` (`common/flows/eos.py:115`), so the fit
  gets `number_of_frames + 1` points: put the relaxed (V0, E0) in the
  `relax` lists yourself. The `initial_relax` key is stored but not fitted.

### W-61 elastic (`forcefields/flows/elastic.py:27` `ElasticMaker`, base `common/flows/elastic.py:32`)
- Both relaxes use `_DEFAULT_RELAX_KWARGS` (`forcefields/flows/elastic.py:19`):
  `relax_kwargs={"fmax": 1e-5}, fix_symmetry=True` (plus `force_field_name`,
  which defaults to CHGNet; override it). Keep these: a default
  `ForceFieldRelaxMaker` (fmax 0.05) gives worse Cij.
- tight relax: `ForceFieldRelaxMaker(relax_cell=True, ...)`; its `output.stress` is the
  `equilibrium_stress`.
- make_deformations: `generate_elastic_deformations(structure, order=2, sym_reduce=True, symprec=...)`
  (`common/jobs/elastic.py:38`) -> list of `Deformation`.
- [map] per deformation: `DeformStructureTransformation(deformation)` then
  `ForceFieldRelaxMaker(relax_cell=False, ...)` (what `run_elastic_deformations`, R,
  `common/jobs/elastic.py:105`, does per item).
- fit: `fit_elastic_tensor(structure, deformation_data, equilibrium_stress, order=2, symprec, stress_sign_factor=1.0)`
  (`common/jobs/elastic.py:209`). Each entry needs keys `stress`,
  `deformation`, `uuid`, `job_dir` (use the slot name for the last two).
  Force-field stress needs no sign change (`stress_sign_correction` = 1.0,
  `common/flows/elastic.py:182`). Returns `ElasticDocument` (K_VRH, G_VRH, ...).

### W-62 phonons (`forcefields/flows/phonons.py:24` `PhononMaker`, base `common/flows/phonons.py:44`)
- relax: `ForceFieldRelaxMaker(relax_kwargs={"fmax": 1e-5})` (flow default).
- supercell: `get_supercell_size(structure, min_length, max_length, prefer_90_degrees)`
  (`common/jobs/phonons.py:284`).
- make_displacements: `generate_phonon_displacements(structure, supercell_matrix, displacement=0.01, sym_reduce=True, symprec, use_symmetrized_structure=None, kpath_scheme="seekpath", code="forcefields")`
  (`common/jobs/phonons.py:402`).
- [map] `ForceFieldStaticMaker` per displacement (`run_phonon_displacements`, R,
  `common/jobs/phonons.py:710`). Also one static on the unit cell for
  `total_dft_energy`.
- postprocess: `generate_frequencies_eigenvectors(**same_settings, displacement_data={"forces": [...], "dirs": [...], "uuids": [...]}, total_dft_energy=E, ...)`
  (`common/jobs/phonons.py:467`). It also needs the kwargs `get_results`
  passes (`common/flows/phonons.py:399`): `static_run_job_dir`,
  `static_run_uuid`, `born_run_job_dir`, `born_run_uuid`,
  `optimization_run_job_dir`, `optimization_run_uuid` (None is fine),
  `create_thermal_displacements`, `store_force_constants`. `uuids` must be
  strings. `store_force_constants` decides whether `phonopy.yaml` holds the
  force constants (`common/schemas/phonons.py:608`); W-63 must pass `True`
  (the flow default), because `compute_gruneisen_param` loads that file.
  `ForceFieldQhaMaker` passes `False` (`forcefields/flows/qha.py:152`). Returns `PhononBSDOSDoc` with `free_energies`, `entropies`,
  `heat_capacities`, `temperatures`. Writes `phonopy.yaml`, band/DOS yaml and PDF
  plots into the cwd.
- Checked in-process on Si: 4 displacements, postprocess 2.4 s.
- Postprocess regenerates the displacements itself, so pass it exactly the
  generation settings (write them to a separate `phonon_setup.json`), and
  forces in displacement order (index slots keep that order).
- Supercell size: the flow default `min_length=20` is too big for CPU. On the
  Si primitive cell, `prefer_90_degrees=True` gave 360 atoms at any
  min_length from 8 to 12 Å (3.3 GB RSS, about 15 s per static). With
  `prefer_90_degrees=False`: 54 / 72 / 128 atoms at 8 / 10 / 12 Å. The
  conventional cell gives 64 atoms at 8 to 10 Å.

### W-63 Grüneisen (`forcefields/flows/gruneisen.py:14` `GruneisenMaker`, base `common/flows/gruneisen.py:31`)
- relax: `ForceFieldRelaxMaker(relax_kwargs={"fmax": 1e-5})`.
- make_volumes: `shrink_expand_structure(structure, perc_vol=0.01)`
  (`common/jobs/gruneisen.py:33`; `.original(...)` returns a `Response`, the
  structures are in `.output["plus"]` and `.output["minus"]`), then a
  fixed-volume relax of plus and minus (`relax_cell=False`). Two small relaxes
  can run inline in this task.
- symmetry check (`run_phonon_jobs`, R, `common/jobs/gruneisen.py:57`): all
  three must share a space group; stop with a clear error if not.
- displacements for ground/plus/minus in one flat folder, then [map] static,
  then postprocess per volume as in W-62. Use the same `supercell_matrix` for
  all three volumes. Pass `filename_phonopy_yaml=f"{label}_phonopy.yaml"`.
- gruneisen: `compute_gruneisen_param(code="forcefields", phonopy_yaml_paths_dict={label: dir}, phonon_imaginary_modes_info={label: bool}, kpath_scheme, symprec, mesh=7000)`
  (`common/jobs/gruneisen.py:162`). Each dict value is a dir holding
  `<label>_phonopy.yaml` (`common/schemas/gruneisen.py:97`).

### W-64 QHA (`forcefields/flows/qha.py:19` `ForceFieldQhaMaker`, base `common/flows/qha.py:33`)
- relax and volumes: the EOS steps of W-60 (default ±5 %, 6 frames).
  Each volume needs a fixed-volume relax (`relax_cell=False`) before its
  displacements. The plan DAG skips that step. For Si and MgO all atoms sit on
  fixed sites, but put the relax in make_volumes (inline) for other inputs.
- supercell: `get_supercell_size` (`common/jobs/qha.py:27`), one matrix for all
  volumes.
- displacements for all volumes in one flat folder -> [map] static ->
  per-volume postprocess as in W-62 (`get_phonon_jobs`, R,
  `common/jobs/qha.py:64`).
- QHA: `calc_thermo_data(phonon_docs, t_min=0, t_max=500, t_step=10)`
  (`common/jobs/qha.py:196`) then
  `analyze_free_energy(phonon_outputs, structure, t_max, pressure, ignore_imaginary_modes=False, eos_type="vinet")`
  (`common/jobs/qha.py:104`; `PhononQHADoc.from_phonon_runs`,
  `common/schemas/qha.py:134`).

### W-65 MPMorph (`forcefields/flows/mpmorph.py:34` `MPMorphMLFFMDMaker`, base `common/flows/mpmorph.py:183`)
- random cell: `get_random_packed_structure(composition, target_atoms, vol_per_atom_source=<float>, packmol_output_dir=...)`
  (`common/jobs/mpmorph.py:309`). Needs `packmol==100.4.0` in requirements
  plus the PATH line from section 3. A float `vol_per_atom_source` avoids the
  default lookup. That lookup downloads a volume table from figshare
  (`common/jobs/mpmorph.py:33`) or needs an MP API key. Checked: `Si32`,
  20 Å^3/atom, in 0.2 s.
- MD: `ForceFieldMDMaker` (`forcefields/md.py:24`).
- Cannot split cleanly: `EquilibriumVolumeMaker.make` (`common/flows/mpmorph.py:71`)
  is a recursive job. It runs MD at 3 strains (default ±20 %), fits P-V with
  `MPMorphPVPostProcess` (`common/jobs/eos.py:425`, 3 points minimum), and
  if V0 is outside [Vmin, Vmax] adds one more MD at the extrapolated strain
  and recurses (R at `:179`, up to `max_attempts=20`).
  Proposed split: [map] MD over a fixed volume grid (5 scales) -> fit task
  that calls `MPMorphPVPostProcess().fit(...)`, and if V0 is not bracketed,
  runs the extra MDs in-process with the same rule (`:135` to `:151`),
  capped at a few attempts -> production MD -> quench (`FastQuenchMaker`
  `:317` or `SlowQuenchMaker` `:394`, each a single task).
  Port as built (coordinator decision after review): V0 is bracketed only when
  the grid pressures change sign; each extra MD goes one grid step past the
  edge instead of upstream's 0.5 `min_strain` (which can reach 1/8 volume),
  at most 3, then the task fails.

### W-66 ApproxNEB (`forcefields/flows/approx_neb.py:17` `ForceFieldApproxNebFromEndpointsMaker`, base `common/flows/approx_neb.py:243`)
- relax host, insert ion: `get_endpoints_and_relax` (R, `common/jobs/approx_neb.py:26`);
  map relax per endpoint with `ForceFieldRelaxMaker`.
- make images: `get_images_and_relax` (R, `:209`) calls
  `get_pathfinder_results(ep_ini, ep_fin, working_ion, n_images, host_chgcar)`
  (`:351`), then `add_selective_dynamics_two_fixed_sites` (`:408`). Hop
  check: `get_hop_distance_from_endpoints` (`:478`), `get_working_ion_index` (`:455`).
- Blocker: the pathfinder builds its potential from a host charge density
  (`ChgcarPotential`, a VASP CHGCAR). The MLFF maker still requires
  `charge_density_path` (`forcefields/flows/approx_neb.py`
  `get_charge_density`). An MLFF has no charge density. Proposal: an optional
  `host_chgcar` file input. If given, use `get_pathfinder_results`. If not
  (the default and the example), make images with
  `Structure.interpolate(ep_fin, nimages=n+1, autosort_tol=...)` and apply
  `add_selective_dynamics_two_fixed_sites`. Then [map] relax per image ->
  `collate_images_single_hop` (`:512`) -> barrier. The coordinator should
  confirm this before W-66 starts.

### W-67 relax screen (`forcefields/jobs.py`)
- [map] per structure: `ForceFieldRelaxMaker` then `ForceFieldStaticMaker`
  (`:199`), with `.original` twice in one clone.
- elemental references: same makers on each element's ground-state cell
  (ship them in `examples/`).
- hull: pymatgen `PhaseDiagram([ComputedEntry(comp, E_total), ...])`,
  `pd.get_e_above_hull(entry)`, `pd.get_form_energy_per_atom(entry)`. No
  atomate2 job exists for this.
- Add a warm-up task before the map (section 4).

## 7. Threads and memory

- Set `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, `OPENBLAS_NUM_THREADS` in the
  executor `env` (section 3) and match `resources.cpus` to them. torch follows
  OMP: the proof clones logged `torch_threads=4`.
- Peak RSS, MACE-MP-0, CPU, float64 (atomate2's MACE default):

  | Run | Wall | Peak RSS |
  |---|---|---|
  | static, 2 to 8 atoms (one process) | 10 to 25 s incl. load | 0.53 to 0.79 GB (all 6 FFs) |
  | static, 54-atom Si supercell | 2.7 s | 1.3 GB |
  | phonon, 4 statics on 360 atoms + postprocess | 70 s | 3.4 GB |

  ```
  54-atom static: 2.73s E/atom=-5.3411 peak RSS MB 1277 (before 715)
  ```
- Sizing: `memory_gb: 4` per clone covers cells up to about 100 atoms. At the
  default map cap of 8 that is 32 GB, more than this host has. For local smoke
  runs set `max_concurrency: 2` (`cpus: 4`) and keep supercells under about
  100 atoms (section 6, W-62).
- Host rules for smoke runs: check `free -g` shows >= 8 GB available, run
  under `flock /tmp/pantheon-materials-run.lock`, keep threads at 4.

# Materials: atomate2 force-field port plan

## Context
We port 8 flows from [atomate2](https://github.com/materialsproject/atomate2) (Materials Project, modified BSD) into native Horus workflows under `workflows/materials/`. All 8 use machine-learned interatomic potentials (MLIPs), so they need no DFT license and run on CPU for small cells. Reference version: atomate2 0.1.8 (`atomate2/forcefields/flows/*.py`).

User decisions (verbatim answers, 2026-12-04):
- Port style: "Native tasks (Recommended)": split each atomate2 flow into Horus tasks, with a `horus_map` over the expensive steps (one per strain, displacement or volume), like the nf-core ports.
- Scope: "Yes, these 8 (Recommended)": EOS, elastic, phonons, Grüneisen, QHA, MPMorph, ApproxNEB, relax screen. Each defaults to MACE-MP-0, with the force field as a `choice` parameter.

## 1. Conventions
- Follow `CONTRIBUTING.md` and the closest existing examples: `workflows/chemistry/w01-uma-nitro-md/` (uv env, MLIP, value artifacts, report) and `workflows/drug-discovery/w04-cmd/workflow.yaml` (`horus_map` fan-out).
- Layout per workflow: `README.md` (CONTRIBUTING template, first line `# W-NN · Title`), `workflow.yaml`, `pyproject.toml` (`horus-runtime` pinned like the newest workflows), `scripts/` (Python, each with a `--selftest` assert mode on a tiny fixture), `examples/` (small input structures committed to the repo).
- Executor: one `uv_python_environment` per workflow, shared by its tasks (`environment_dir: "../../.horus_uv_env_wNN"`). The exact pins come from `docs/design/materials-conventions.md` (Wave 0).
- Science calls: use atomate2 / pymatgen / phonopy functions (for example the job functions behind each Maker: deformation generation, displacement generation, EOS fit, elastic fit, phonon postprocess). Do not reimplement physics that atomate2 already ships. Do not run a whole atomate2 flow inside one task (`run_locally` of the full flow is not allowed). Running one atomate2 *job* inside one task is fine.
- Force field: a `choice` artifact `force_field`, default `MACE-MP-0`, options = the MLFFs that install and run on CPU in the shared env (decided in Wave 0). Passed to atomate2 as `force_field_name`.
- Every heavy task has `resources` sized for one CPU node by default. A `_gpu` anchor is documented for larger cells.
- Outputs: `.csv`/`.tsv` render as tables and `.html` as a page. Each workflow ends with a `report` task that writes `report.html` (plots inline, as SVG or base64 PNG; no CDN needed) and a summary `.csv` or `.json`.
- Root artifacts are uploadable `file`/folder inputs with defaults under `examples/`. Numbers carry `min`/`max`/`step`. Enums are `choice`.
- `horus sanitize workflow.yaml` must be clean (CI check).

## 2. Shared files (Step A, done by the coordinator)
`docs/plans/materials-atomate2.md` (this file), `workflows/materials/README.md`, the `### Materials` section in the root `README.md` (W-60 to W-67), and `materials` in the CONTRIBUTING domain list. Engineers do not edit these. Covers (`.github/scripts/covers.json`, `assets/`) are added in a final wave by one worker.

## 3. The 8 workflows
Each DAG below is a target. The engineer can merge or split tasks after reading the atomate2 source, but must keep the map fan-out and report why in `worker_done`. Example inputs are small cells (2 to 16 atoms) so a local CPU smoke run finishes in about 20 minutes.

| W | Dir | atomate2 source | Target DAG | Example |
|---|---|---|---|---|
| W-60 | `w01-mlff-eos` | `forcefields/flows/eos.py` `ForceFieldEosMaker` | relax → make_volumes → [map] fixed-volume relax → fit_eos → report (E-V curve, V0, B0, B') | Si, Cu |
| W-61 | `w02-mlff-elastic` | `forcefields/flows/elastic.py` `ElasticMaker` | tight relax → make_deformations → [map] relax per deformation → fit_tensor → report (Cij, K_VRH, G_VRH, stability) | Si or Al |
| W-62 | `w03-mlff-phonons` | `forcefields/flows/phonons.py` `PhononMaker` | relax → make_displacements (phonopy supercell) → [map] static per displacement → postprocess → report (band structure, DOS, F/S/Cv vs T) | Si or NaCl |
| W-63 | `w04-mlff-gruneisen` | `forcefields/flows/gruneisen.py` `GruneisenMaker` | relax → make_volumes (V0, V±) → displacements for all volumes in one flat folder → [map] static → postprocess per volume → gruneisen → report (mode Grüneisen bands, average γ) | Si |
| W-64 | `w05-mlff-qha` | `forcefields/flows/qha.py` `ForceFieldQhaMaker` | relax → make_volumes → displacements for all volumes (flat) → [map] static → phonons per volume → phonopy QHA → report (thermal expansion, G(T), B(T)) | Si or MgO |
| W-65 | `w06-mlff-mpmorph` | `forcefields/flows/mpmorph.py` `MPMorphMLFFMDMaker` (+ slow/fast quench) | build random cell from composition → [map] MD per volume scale → fit equilibrium volume → production MD → quench → report (density, RDF, energy trace) | a small oxide or Si liquid, 32 to 64 atoms, short MD |
| W-66 | `w07-mlff-approxneb` | `forcefields/flows/approx_neb.py` `ForceFieldApproxNebFromEndpointsMaker` | relax host → insert working ion at sites → relax endpoints → make images → [map] image relax (per hop × image) → barrier → report (energy profile per hop, barrier table) | a small Li or Na host |
| W-67 | `w08-mlff-relax-screen` | `forcefields/jobs.py` relax + static makers | structure folder → [map] relax + static per structure → collect → convex hull from the library plus elemental references relaxed with the same MLFF → report (E/atom, E above hull, table) | 8 to 12 small structures of one chemical system |

### Coordinator decisions after Wave 0 (see `docs/design/materials-conventions.md` section 6)
- W-64: add a fixed-volume relax per volume (inline in make_volumes or as its own map) before the displacements.
- W-65: [map] MD over a fixed grid of 5 volume scales, then a fit task with `MPMorphPVPostProcess`. If V0 is not bracketed, the fit task runs the extra MDs in-process with atomate2's rule, capped at 3 attempts. Then production MD, then quench (fast by default, slow as a choice).
- W-66: optional `host_chgcar` file input. Without it (the default and the example), make images with `Structure.interpolate` plus `add_selective_dynamics_two_fixed_sites`. With it, use `get_pathfinder_results`. Then [map] relax per image, then `collate_images_single_hop` and the barrier. The README states that linear interpolation is the MLFF-only path.
- The env, `force_field` options and call pattern come from the conventions doc. Do not re-derive them.

## 4. Test plan (per workflow)
1. Every script: `--selftest` passes.
2. `horus sanitize workflow.yaml` clean.
3. Local CPU smoke run: `uv sync && uv run horus run workflow.yaml --no-tui`, under about 20 min, then a second run to confirm `skip_if_complete` skips everything. Evidence: log tail plus the key numbers (for example B0 for Si near 88 GPa with MACE-MP-0; record whatever the MLFF gives, do not tune to match).
4. Host safety (31 GB shared machine): before a local run, check `free -g` shows at least 8 GB available, and wrap the run in `flock /tmp/pantheon-materials-run.lock`. Cap torch threads (`OMP_NUM_THREADS=4`).

## 5. Team execution
- Feature branch: `more-lirbaries` (this worktree). Run: one Orca run.
- Wave 0: one spike worker writes `docs/design/materials-conventions.md`: current horus-runtime version and sanitize, the uv env pins that resolve on CPU (atomate2 0.1.8 + phonopy + MACE + CHGNet + others), which MLFFs load offline or download weights, a 1-task proof that MACE-MP-0 static runs through `horus run`, and the map syntax in the current runtime.
- Wave 2: engineers, one per workflow, each in its own child worktree off `more-lirbaries`, in two batches of 4 (host memory). Write scope: only `workflows/materials/wNN-*/`.
- Wave 3: read-only reviewers (correctness with `/code-review high`, plus science/conventions). Wave 3b: one fix worker, max 2 rounds.
- Wave 4: merge the 8 branches into `more-lirbaries`; one worker adds covers and runs an E2E smoke of all 8 from the merged branch.
- No push or PR until the user asks.

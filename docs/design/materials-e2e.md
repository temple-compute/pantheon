# Materials E2E check (W-60 to W-67)

Run on 2026-12-04 on branch `materials-e2e` (off `more-lirbaries`, head `bc6d91b`),
on the shared host (16 cores, 31 GB). The 8 workflows ran one at a time, each
under `flock /tmp/pantheon-materials-run.lock`, with at least 8 GB free before
each run and 4 threads.

Steps per workflow:
1. Delete `horus_workflow_results/`, `uv sync`, `uv run horus run workflow.yaml --no-tui`.
2. Run again: every task must be skipped.
3. `horus package workflow.yaml`: the zip must hold `examples/`.
4. Screenshot `results/report.html` in headless Chromium.
5. Change one parameter in `workflow.yaml`, run again, then restore the file.

## Results

| W | Run 1 (exit, wall) | Key numbers (MACE-MP-0, defaults) | Run 2 | Package | Report | Step 5: change, what re-ran | Result |
|---|---|---|---|---|---|---|---|
| W-60 EOS | 0, 43 s | B0 74.8 GPa, B' 4.80, V0 40.61 Å³ (7-point BM fit) | 5/5 skipped | `examples/Si.cif` | 2 SVG, 2 tables | `force_field` CHGNet: all 5 tasks and 6 clones re-ran, B0 70.2 GPa | pass |
| W-61 elastic | 0, 81 s | C11 103.0, C12 60.6, C44 31.2 GPa; K_VRH 74.7, G_VRH 26.7 GPa; stable | 5/5 skipped | `examples/Si.cif` | 2 SVG, 1 table | `max_strain` 0.005: tight relax skipped, the other 4 tasks and 6 clones re-ran | pass, with bug 1 |
| W-62 phonons | 0, 95 s | max 11.19 THz, no imaginary modes, F(300 K) 1.26 kJ/mol, 72-atom supercell | 5/5 skipped | `examples/Si.cif` | 2 images, 2 tables | `force_field` CHGNet: all 5 tasks and 6 clones re-ran, max 13.62 THz | pass |
| W-63 Grüneisen | 0, 124 s | mean γ(300 K) 1.110, average γ 1.844, 120 q-points | 6/6 skipped | `examples/Si.cif` | 2 images, 2 tables | `mesh` 5000: only gruneisen and report re-ran, 84 q-points | pass |
| W-64 QHA | 0, 234 s | αV(300 K) 21.47e-6 /K, B(300 K) 74.5 GPa, 7 of 7 volumes | 7/7 skipped | `examples/Si.cif` | 2 images, 3 tables | `pressure` 1 GPa: only qha and report re-ran, B(300 K) 78.2 GPa | pass |
| W-65 MPMorph | 0, 511 s | V0 732.9 Å³ (bracketed, 0 extra MDs), liquid 2.04 g/cm³, quenched 2.32 g/cm³ | 6/6 skipped | no `examples/` (no file input) | 4 SVG, 3 tables | `quench_n_steps` 500: quench re-ran, same output (slow mode only), report skipped. `n_steps_production` 500: production, quench and report re-ran | pass |
| W-66 ApproxNEB | 0, 75 s | Ea 0.668 eV, 2 of 2 hops successful | 6/6 skipped | `examples/Si.cif`, `Si_Li_sites.json`, `no_chgcar` (0 bytes) | 2 SVG, 1 table | `n_images` 3: images, 6 clones, barrier and report re-ran | pass |
| W-67 screen | 0, 60 s | 4 of 10 on the hull (Al2Ni C1, Al3Ni2 D513, AlNi3 L12, AlNi B2) | 4/4 skipped | `examples/structures/` (10), `examples/references/` (2) | 2 SVG, 1 table | `fmax` 0.05: all 4 tasks and 10 clones re-ran | pass |

No run logged an ERROR or a traceback. Every run 2 finished in 0 to 1 s.

## Bugs

1. **Major. W-61 gives a wrong tensor when the smallest strain is small**
   (`w02-mlff-elastic/scripts/elastic.py:28-32`, `:76`). The strain relaxes use
   `fix_symmetry=True` with atomate2's `symprec=1e-2`. The strains are
   `linspace(-max_strain, max_strain, n_strains)` without the zero, so the
   smallest one is `2 * max_strain / (n_strains - 1)`. When it is small, the
   strained cell still reads as cubic, and ASE `FixSymmetry` turns its stress
   into a hydrostatic one. Measured on the relaxed 8-atom Si (a = 5.455 Å),
   e11 strain, diagonal stress in kbar: 0.0025 gives [-1.853, -1.853, -1.853]
   with fix_symmetry and [-2.563, -1.499, -1.499] without it. At 0.005 and
   0.01 both settings give the same stress. symprec is a distance in Å, so the
   cutoff depends on the cell size. The allowed parameters reach the bug:
   `max_strain` 0.005 with the default 5 strains, and the default `max_strain`
   0.01 with `n_strains` 9 or 11 (smallest strain 0.0025 or 0.002). With
   `max_strain` 0.005, the workflow reports C11 84.1, C12 70.0, G_VRH 17.4 GPa
   (0.01 gives 103.0, 60.6, 26.7) and still says "stable". atomate2's
   ElasticMaker has the same setting, but its default strains are 0.005 and
   up. Fix: pass `fix_symmetry=False` for the strain relaxes (the cell is
   fixed, so only the atoms move), or `symprec=1e-5`.
2. **Major. A non-CIF structure uploaded in the hosted app is read as CIF**
   (see static check a). Entry reads: `w01-mlff-eos/scripts/eos.py:47`,
   `w02-mlff-elastic/scripts/elastic.py:45`, `w03-mlff-phonons/scripts/phonons.py:48`,
   `w04-mlff-gruneisen/scripts/gruneisen.py:57`, `w05-mlff-qha/scripts/qha.py:65`,
   `w07-mlff-approxneb/scripts/neb.py:51`. Repro: put POSCAR or pymatgen JSON
   content in a file named `Si.cif`. `Structure.from_file` then raises
   `ValueError: Invalid CIF file with no structures!`. Fix: add a
   `read_structure(path)` helper. It tries `Structure.from_file`, and on
   `ValueError` falls back to `Structure.from_str(text, fmt)` for json,
   poscar and cif. Use it only at those 6 entry reads.
3. **Minor. W-66: a gzipped CHGCAR upload cannot be read**
   (`w07-mlff-approxneb/scripts/neb.py:150`). The upload is stored as
   `no_chgcar`. `Chgcar.from_file` uses monty `zopen`, which picks the codec
   from the file extension, so `CHGCAR.gz` content is read as plain text.
   This comes from the code, not from a run. Fix: check for the gzip magic
   bytes and open with `gzip.open`, or say "uncompressed CHGCAR" in the
   artifact description.
4. **Nit. W-67 report: an entry off the hull shows 0.000 eV/atom**
   (`w08-mlff-relax-screen/scripts/report.py:77`, bar labels). AlNi_L10 relaxes
   into B2 (P4/mmm to Pm-3m) and ends 0.28 meV/atom above the hull, so
   `on_hull` is False. With 3 decimals, its bar reads 0.000, the same as the
   4 hull entries. Fix: print 4 decimals, or mark entries that are on the hull.
5. **Nit. W-65: `examples/a-Si32_MACE-MP-0.cif` is not in the package.** It is
   a reference output named in the README, not an input, so `horus package`
   leaves it out. Fix: none needed. Optionally, say in the README that it is
   only in the repo.

## Static check a: uploaded file name

- horus-runtime 0.12.0 has no upload step. Root inputs are fetched from the
  `orchestrator_target` to `<working dir>/<declared file name>`
  (`horus_runtime/core/transfer/generic.py:95`, `PurePosixPath(artifact.path).name`).
- Hosted (tc-os checkout of 2026-11-21, which may be older than the deployed
  app): `tc-plugins/src/tc_plugins/transfer/s3_transfer.py`, class
  `S3ToLocalTransfer`, uses `name = artifact.path.name` and downloads the blob
  to `working_directory / name`. The upload's file name is stored only as
  metadata (`RunArtifact.filename`) and does not change the path.
- So an uploaded POSCAR or JSON lands as `Si.cif` with POSCAR or JSON
  content. pymatgen picks the parser from the name and fails (bug 2). The
  artifact description promises "CIF, POSCAR, pymatgen JSON". Files the
  workflow writes for its own tasks have correct names. W-67 is not affected,
  because the files in an uploaded folder keep their own names.

## Static check b: 5 items from the fix round

| Item | Code | Holds |
|---|---|---|
| rmtree of map producer folders | `shutil.rmtree(out, ignore_errors=True)` before writing items in all 8 (`eos.py:77`, `elastic.py:64`, `phonons.py:71`, `gruneisen.py:78`, `qha.py:122`, `mpmorph.py:135`, `neb.py:156`, `screen.py:102`) | yes |
| Unconverged relax stops | `converged()` / `_relax()` raise `SystemExit` when `not doc.is_force_converged` (`eos.py:35-39`, `elastic.py:35-41`, `phonons.py:50`, `gruneisen.py:46`, `qha.py:54`) | yes |
| W-60 7-point fit | `eos.py:104` puts the relaxed cell first, then the 6 fixed-volume relaxes. The run shows `n_points = 7` | yes |
| W-65 `check_md` | `mpmorph.py:57-70` exits 3 on non-finite values, mean T above 2x target, \|P\| above 1e4 kbar, or a distance below 0.5 Å. Called after every MD (`:86`) | yes |
| W-66 failed hop left out | `neb.py:233-236` marks a hop with dropped images as failed. `:267` takes the headline minimum only over `successful` hops | yes |

## Evidence

Logs, report copies, zips and screenshots are in the worker scratchpad
(`/tmp/claude-1000/-home-cdominguez-orca-workspaces-pantheon-materials-e2e/e527c84a-5a67-4420-80d8-ca66aff843d1/scratchpad/logs/<w>/run{1,1b,2,3}.log` and `.../scratchpad/shots/<w>.png`). W-60 and W-61 run 1 was
repeated (run1b) from a clean state to save the default-parameter report.

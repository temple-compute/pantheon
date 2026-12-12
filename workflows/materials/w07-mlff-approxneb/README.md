# W-66 · ApproxNEB Ion Migration

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/approxneb-ion-migration-4fa8d2?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Migration barriers of a working ion in a host crystal from a machine-learned force field.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

A native port of atomate2's ApproxNEB flow (`ForceFieldApproxNebFromEndpointsMaker`, atomate2 0.1.8). The host is relaxed, the working ion is inserted at each endpoint site and relaxed, and each hop gets a set of images relaxed in parallel with the ion and the atom farthest from it held fixed. atomate2's `collate_images_single_hop` and emmet's barrier spline give the forward and reverse barriers. MACE-MP-0 is the default force field and runs on CPU. The workflow has 6 tasks.

Without a host CHGCAR, images come from linear interpolation between the relaxed endpoints. This is the MLFF-only path: an MLFF has no charge density for atomate2's pathfinder. A straight path can overestimate the barrier of a curved hop. A CHGCAR must describe the relaxed host cell (same atoms, lattice lengths within 5 %), else the run stops.

All relaxes use atomate2's default force threshold (0.1 eV/Å, 500 steps); `barriers.csv` counts the image relaxes that did not converge. A hop with a failed image is marked failed, since the missing image may be the saddle, and does not set the lowest barrier.

## Pipeline

```
host_relax   relax the empty host, cell included          ──► results/host.json
endpoints    insert the ion at each site, relax            ──► results/endpoints.json
images       linear interpolation or CHGCAR pathfinder     ──► image_inputs/h0-1_i01.json ..., results/hops.json
image_relax  [map] fixed-cell relax per hop and image      ──► image_relaxes/h0-1_i01/relax.json ...
barrier      collate each hop, spline barrier              ──► results/barriers.csv, profiles.csv, profile_fit.csv, neb.json
report       energy profile per hop, barrier table         ──► results/report.html
```

## Inputs / Outputs

- `host_structure`: the empty host cell or supercell (CIF, POSCAR, pymatgen JSON). Example: `examples/Si.cif`, 8-atom diamond Si.
- `sites`: JSON with `sites` (index to fractional coordinates) and `hops` (pairs like `"0+1"`). Example: `examples/Si_Li_sites.json`, Li on three tetrahedral sites and two hops through the hexagonal site.
- `host_chgcar`: optional VASP CHGCAR of the host; the empty default `examples/no_chgcar` selects linear interpolation.
- `results/barriers.csv`: per hop the distance, images that finished, images not converged, forward and reverse barrier (eV), state and failure reason.
- `results/profiles.csv`, `results/profile_fit.csv`: energy along each path, computed frames and spline.
- `results/neb.json`: the summary, with energies and relaxed images per hop.
- `results/report.html`: the lowest barrier, one energy profile per hop and the barrier table.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `host_structure` | `examples/Si.cif` | CIF, POSCAR or pymatgen JSON |
| `sites` | `examples/Si_Li_sites.json` | JSON |
| `host_chgcar` | `examples/no_chgcar` | VASP CHGCAR; empty for linear interpolation |
| `working_ion` | `Li` | Li, Na, K, Mg, Ca, Zn or Al |
| `force_field` | `MACE-MP-0` | MACE-MP-0, MACE-MPA-0, MACE-MP-0b3, CHGNet, MatPES-PBE or MatPES-r2SCAN |
| `n_images` | 5 | Images per hop |
| `selective_dynamics` | `fix_two_atoms` | Fix the ion and the farthest atom, or relax all atoms |
| `min_images_per_hop` | 3 | Successful images, endpoints included, for a hop to count |

Hops shorter than twice the ion's average ionic radius are skipped, as in atomate2. CHGNet loads the legacy `chgnet` package weights (CHGNet 0.3.0, MPtrj), not MatPES CHGNet.

## References

- [atomate2](https://github.com/materialsproject/atomate2) (`forcefields/flows/approx_neb.py`, `common/jobs/approx_neb.py`) and its paper: Ganose et al., [Digital Discovery 4, 1944 (2025)](https://doi.org/10.1039/D5DD00019J)
- ApproxNEB: Rong et al., An efficient algorithm for finding the minimum energy path for cation migration in ionic materials, [J. Chem. Phys. 145, 074112 (2016)](https://doi.org/10.1063/1.4960790)
- [pymatgen-analysis-diffusion](https://github.com/materialsvirtuallab/pymatgen-analysis-diffusion) (`NEBPathfinder`) and [emmet](https://github.com/materialsproject/emmet) (`NebResult`)
- MACE-MP-0: Batatia et al., [arXiv:2401.00096](https://arxiv.org/abs/2401.00096)
- [pymatgen](https://pymatgen.org/)

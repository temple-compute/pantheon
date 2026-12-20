# W-87 · CP2K Cutoff Convergence

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/cp2k-cutoff-convergence-1bdaf2?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

The cheapest `CUTOFF` and `REL_CUTOFF` that meet your energy and force thresholds, for every structure in a folder, with CP2K Quickstep.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Give a folder of periodic structures. The workflow runs CP2K 2026.2 (`cp2k.psmp`, conda-forge MPICH build) PBE single points with forces: first one per `CUTOFF` value at a fixed `REL_CUTOFF`, then one per `REL_CUTOFF` value at the chosen `CUTOFF`. Each point is compared with the densest setting of its sweep, and the cheapest value from which every denser value stays within the thresholds is picked. Basis sets and GTH potentials come from the data files that ship with CP2K (`BASIS_MOLOPT`, `GTH_POTENTIALS`). Γ-only insulators use OT; k-point meshes and smearing use diagonalization with Broyden mixing. The workflow has 5 tasks.

## Pipeline

```
setup        read structures, k-mesh and SCF scheme per structure, one point per CUTOFF   ──► cutoff_points/, results/setup.json
cutoff_sweep [map] cp2k.psmp energy and forces per CUTOFF at the fixed REL_CUTOFF        ──► cutoff_runs/<slot>/
pick         cheapest CUTOFF within the thresholds, one point per REL_CUTOFF              ──► rel_points/, results/cutoff_pick.json
rel_sweep    [map] cp2k.psmp energy and forces per REL_CUTOFF at the chosen CUTOFF       ──► rel_runs/<slot>/
report       errors against the densest setting, chosen values, multigrid counts, plots  ──► results/report.html, summary.csv, recommended.json, convergence.png
```

## Inputs / Outputs

- `structures/`: CIF, POSCAR or extended XYZ files, up to 64 atoms each. An optional `<name>.json` next to a structure sets its own `kspacing`, `smearing`, `electronic_temperature`, `basis_set` or `potential`. The examples are silicon (diamond, 8 atoms, k-points), aluminium (fcc, 4 atoms, `Al.json` turns smearing on) and a water molecule in an 8 Å box (`H2O.json` sets Γ only, so OT). One atom of each crystal is moved 0.05 Å so the forces are not zero by symmetry.
- `results/recommended.json`: per structure, the chosen `CUTOFF` and `REL_CUTOFF`, their energy and force errors, the multigrid counts, whether each converged inside the tested range, and the points that failed.
- `results/summary.csv`: per point, the settings, k-mesh, total energy, energy (meV/atom) and force (meV/Å) errors, largest force, `count for grid` values and the share on the finest grid, SCF steps, peak memory per process and wall time.
- `results/report.html` and `results/convergence.png`: the tables and the energy and force errors against `CUTOFF` and `REL_CUTOFF`, with the thresholds and the chosen values marked.
- `cutoff_runs/`, `rel_runs/`: the CP2K input and output of every point.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `cutoffs` | `100 150 200 300 400 500 600 800 1000` | `CUTOFF` values (Ry) tested at the fixed `REL_CUTOFF`; the largest is the reference |
| `rel_cutoff` | 60 | `REL_CUTOFF` (Ry) during the `CUTOFF` sweep |
| `rel_cutoffs` | `20 30 40 50 60 80 100` | `REL_CUTOFF` values (Ry) tested at the chosen `CUTOFF`; the largest is the reference |
| `ngrids` | 4 | `NGRIDS`, the number of multigrid levels |
| `kspacing` | 0.3 | Largest k-point spacing (1/Å, 2π included) for a Monkhorst-Pack mesh; 0 runs at Γ only |
| `smearing` | `off` | Fermi-Dirac smearing for metals; a `<name>.json` overrides it per structure |
| `electronic_temperature` | 300 K | Fermi-Dirac electronic temperature when smearing is on |
| `basis_set` | `DZVP-MOLOPT-SR-GTH` | Basis name from `BASIS_MOLOPT`, used with the `GTH-PBE` potentials |
| `e_tol`, `f_tol` | 1 meV/atom, 5 meV/Å | Thresholds against the densest setting |

## Results on the examples

| | Chosen `CUTOFF` | Chosen `REL_CUTOFF` |
|---|---|---|
| Si8, 4 × 4 × 4 k-points, diagonalization | 100 Ry (0.02 meV/atom and 0.3 meV/Å against 1000 Ry) | 20 Ry (0.26 meV/atom and 4.3 meV/Å against 100 Ry) |
| Al4, 6 × 6 × 6 k-points, Fermi-Dirac 300 K | 100 Ry (0.001 meV/atom and 0.14 meV/Å against 1000 Ry) | 20 Ry (0.03 meV/atom and 0.64 meV/Å against 100 Ry) |
| H2O in an 8 Å box, Γ, OT | 600 Ry (0.76 meV/atom and 4.0 meV/Å against 1000 Ry; 500 Ry gives 1.5 meV/atom) | 40 Ry (0.003 meV/atom and 0.09 meV/Å against 100 Ry) |

The molecule needs six times the cutoff of the two crystals, and its energy closes in on the reference unevenly (2.1 meV/atom at 200 Ry, 2.9 at 300 Ry), which is why the pick requires every denser point to stay inside the thresholds. Silicon and aluminium already meet the thresholds at the lowest values tested; add lower values to `cutoffs` and `rel_cutoffs` to find their cheapest point. The whole run takes 17 to 24 minutes on one 2-core node (m7i.xlarge, two MPI ranks per point, one point at a time): each CP2K run took 3 to 62 s and the largest process peaked at 1191 MiB. For cells larger than the examples, raise the per-point `walltime`, `cpus` and `memory_gb` of the two maps.

Semicore potentials need far more grid. In a test run of the same flow on rocksalt Mg4O4 (Mg `GTH-PBE-q10`, Γ only, OT), the total energy still moved 5 to 6 mHa between 600, 800 and 1000 Ry, mostly in the exchange-correlation term, so the structure ends "not converged inside the range": extend `cutoffs` well above 1000 Ry for such elements. The same run shows why neighbouring points can agree by accident: in the 4.21 Å cell, 250 and 300 Ry rounded to the same 45-point finest FFT grid and gave the same energy to 1e-7 Ha.

## References

- [CP2K](https://www.cp2k.org), the [2026.2 input reference](https://manual.cp2k.org/cp2k-2026_2-branch/CP2K_INPUT.html) and the manual's guide [How to Converge the CUTOFF and REL_CUTOFF](https://manual.cp2k.org/cp2k-2026_2-branch/methods/dft/cutoff.html)
- T. D. Kühne et al., CP2K: An electronic structure and molecular dynamics software package - Quickstep: Efficient and accurate electronic structure calculations, J. Chem. Phys. 152, 194103 (2020), [doi:10.1063/5.0007045](https://doi.org/10.1063/5.0007045)
- J. VandeVondele et al., Quickstep: Fast and accurate density functional calculations using a mixed Gaussian and plane waves approach, Comput. Phys. Commun. 167, 103 (2005), [doi:10.1016/j.cpc.2004.12.014](https://doi.org/10.1016/j.cpc.2004.12.014)
- J. VandeVondele and J. Hutter, Gaussian basis sets for accurate calculations on molecular systems in gas and condensed phases, J. Chem. Phys. 127, 114105 (2007), [doi:10.1063/1.2770708](https://doi.org/10.1063/1.2770708) (MOLOPT)
- S. Goedecker, M. Teter and J. Hutter, Separable dual-space Gaussian pseudopotentials, Phys. Rev. B 54, 1703 (1996), [doi:10.1103/PhysRevB.54.1703](https://doi.org/10.1103/PhysRevB.54.1703), and M. Krack, Theor. Chem. Acc. 114, 145 (2005), [doi:10.1007/s00214-005-0655-y](https://doi.org/10.1007/s00214-005-0655-y) (GTH-PBE)
- CP2K is GPL-2.0-or-later; the workflow installs it from [conda-forge](https://github.com/conda-forge/cp2k-feedstock) at run time and uses the data files that ship with it.

# W-80 · QE Convergence Sweep

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/qe-convergence-sweep-9f0195?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

The cheapest plane-wave cutoff and k-point mesh that meet your energy, force and stress thresholds, for every structure in a folder, with Quantum ESPRESSO.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Give a folder of periodic structures. The workflow downloads the SSSP 1.3.0 PBE pseudopotentials they need from the Materials Cloud Archive, then runs Quantum ESPRESSO 7.6 (`pw.x`, conda-forge MPICH build) SCF calculations with forces and stress in parallel: one per `ecutwfc` value (with `ecutrho` at 8 × for ultrasoft and PAW potentials, 4 × for norm-conserving ones) and one per k-point mesh. Each point is compared with the densest setting, and the cheapest cutoff and mesh from which every denser setting stays within the thresholds are picked. The workflow has 4 tasks.

## Pipeline

```
setup        read structures, fetch SSSP pseudopotentials, one point per cutoff and per mesh   ──► pseudos/, ecut_points/, k_points/, results/setup.json
ecut_sweep   [map] pw.x SCF with forces and stress per ecutwfc value                         ──► ecut_runs/<slot>/
k_sweep      [map] pw.x SCF with forces and stress per k-point mesh                          ──► k_runs/<slot>/
report       errors against the densest setting, chosen cutoff and mesh, plots               ──► results/report.html, summary.csv, recommended.json, convergence.png
```

## Inputs / Outputs

- `structures/`: CIF, POSCAR, extended XYZ or pw.x input (`.pwi`) files, up to 64 atoms each. CIF files are reduced to the primitive cell. The examples are silicon (diamond) and aluminium (fcc) at their experimental lattice constants.
- `results/recommended.json`: per structure, the chosen `ecutwfc`/`ecutrho` and k-mesh, whether each converged inside the tested range, the reference settings and the SSSP recommended cutoffs.
- `results/summary.csv`: per point, the cutoffs, mesh, irreducible k-points, total energy, the energy (meV/atom), force (meV/Å) and stress (kbar) errors, pressure, SCF iterations and wall time.
- `results/report.html` and `results/convergence.png`: the tables and the energy error against cutoff and mesh, with the threshold and the chosen value marked.
- `ecut_runs/`, `k_runs/`: the `pw.x` input and output of every point.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `library` | `efficiency` | SSSP 1.3.0 PBE library: `efficiency` or `precision` |
| `ecutwfc` | `20 25 30 35 40 50 60 80` | Wavefunction cutoffs to test (Ry); the largest is the reference |
| `kspacing` | `0.5 0.4 0.3 0.25 0.2 0.15 0.12 0.1 0.08` | k-point spacings (1/Å, 2π included); the densest mesh is the reference |
| `kspacing_for_ecut` | 0.2 | k-point spacing used during the cutoff sweep |
| `ecut_for_k` | `sssp` | `ecutwfc` used during the k-point sweep; `sssp` takes the largest SSSP cutoff of the structure's elements |
| `dual` | `auto` | `ecutrho / ecutwfc`; `auto` is 8 for ultrasoft or PAW, 4 for norm-conserving |
| `occupations` | `smearing` | `smearing` for metals and small gaps, `fixed` for insulators |
| `smearing`, `degauss` | `mv`, 0.02 Ry | Smearing type and width |
| `e_tol`, `f_tol`, `s_tol` | 1 meV/atom, 10 meV/Å, 1 kbar | Thresholds against the densest setting |

On the examples, aluminium needs a 27 × 27 × 27 mesh for 1 meV/atom with 0.02 Ry cold smearing, and silicon converges at 9 × 9 × 9 with fixed occupations against 17 × 17 × 17 with smearing: smearing a semiconductor costs k-points.

## References

- [Quantum ESPRESSO](https://www.quantum-espresso.org) and its [pw.x input documentation](https://www.quantum-espresso.org/Doc/INPUT_PW.html)
- P. Giannozzi et al., QUANTUM ESPRESSO: a modular and open-source software project for quantum simulations of materials, J. Phys.: Condens. Matter 21, 395502 (2009), [doi:10.1088/0953-8984/21/39/395502](https://doi.org/10.1088/0953-8984/21/39/395502)
- P. Giannozzi et al., Advanced capabilities for materials modelling with Quantum ESPRESSO, J. Phys.: Condens. Matter 29, 465901 (2017), [doi:10.1088/1361-648X/aa8f79](https://doi.org/10.1088/1361-648X/aa8f79)
- G. Prandini, A. Marrazzo, I. E. Castelli, N. Mounet and N. Marzari, Precision and efficiency in solid-state pseudopotential calculations, npj Comput. Mater. 4, 72 (2018), [doi:10.1038/s41524-018-0127-2](https://doi.org/10.1038/s41524-018-0127-2)
- SSSP on the [Materials Cloud Archive](https://archive.materialscloud.org/record/2023.65) (record CC BY 4.0; each pseudopotential family keeps its own license, listed in the record's LICENSE.txt). The workflow downloads the files at run time and does not redistribute them.
- N. Marzari, D. Vanderbilt, A. De Vita and M. C. Payne, Thermal contraction and disordering of the Al(110) surface, Phys. Rev. Lett. 82, 3296 (1999), [doi:10.1103/PhysRevLett.82.3296](https://doi.org/10.1103/PhysRevLett.82.3296) (cold smearing)

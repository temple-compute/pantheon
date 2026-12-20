# W-81 · QE Equation of State

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/qe-equation-of-state-bc143f?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Equilibrium volume, bulk modulus and lattice constant for every structure in a folder, from a Birch-Murnaghan fit to Quantum ESPRESSO energies.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Give a folder of periodic structures near their equilibrium. The workflow downloads the SSSP 1.3.0 PBE pseudopotentials they need from the Materials Cloud Archive, scales each cell isotropically over a range of volumes and runs Quantum ESPRESSO 7.6 (`pw.x`, conda-forge MPICH build) at every volume in parallel, with the same k-point mesh and plane-wave cutoff throughout. A third-order Birch-Murnaghan fit per structure gives V0, E0, B0 and B0', and the cell lengths at V0. The pressure from the `pw.x` stress is checked against −dE/dV of the fit: a large gap flags a cutoff or mesh that is too low. The workflow has 3 tasks.

## Pipeline

```
setup     read structures, fetch SSSP pseudopotentials, one scaled cell per volume   ──► pseudos/, points/, results/setup.json
volumes   [map] pw.x SCF (or fixed-cell relax) with stress per volume                ──► runs/<slot>/
report    Birch-Murnaghan fit, stress check, plots                                    ──► results/report.html, summary.csv, eos.json, eos.png
```

## Inputs / Outputs

- `structures/`: CIF, POSCAR, extended XYZ or pw.x input (`.pwi`) files, up to 64 atoms each, near their equilibrium volume. CIF files are reduced to the primitive cell. An optional `<name>.json` next to a structure sets its own `occupations`, `smearing` and `degauss`. The examples are silicon (diamond, with `Si.json` setting fixed occupations) and aluminium (fcc) at their experimental lattice constants.
- `results/eos.json`: per structure, V0 (Å³/atom), E0 (eV/atom), B0 (GPa), B0', the fit residual, whether V0 lies inside the volume range, the largest stress-versus-fit pressure gap, the primitive cell lengths at V0 and, for CIF input, the conventional lengths at V0.
- `results/summary.csv`: per volume, the volume and energy per atom, pressure, SCF iterations and wall time.
- `results/report.html` and `results/eos.png`: E(V) with the fit, and the `pw.x` pressure against −dE/dV of the fit.
- `runs/`: the `pw.x` input and output of every volume. Volumes whose SCF did not converge are listed in the report and left out of the fit.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `library` | `efficiency` | SSSP 1.3.0 PBE library: `efficiency` or `precision` |
| `ecutwfc` | `sssp*2` | Wavefunction cutoff (Ry): a number, or `sssp*F` for F times the largest SSSP cutoff of the structure's elements |
| `dual` | `auto` | `ecutrho / ecutwfc`; `auto` takes the largest SSSP ratio of the structure's elements (8, 12 for Fe and Mn, 4 for norm-conserving) |
| `kspacing` | 0.1 | k-point spacing (1/Å, 2π included) for the input cell; every volume uses the same mesh |
| `points` | 7 | Number of volumes (5 to 15) |
| `volume_range` | 0.06 | Volumes from (1 − range) to (1 + range) times the input volume |
| `calculation` | `scf` | `scf`, or `relax` to relax the atoms at each fixed cell |
| `occupations` | `smearing` | `smearing` for metals and small gaps, `fixed` for insulators; a `<name>.json` overrides it per structure |
| `smearing`, `degauss` | `mv`, 0.02 Ry | Smearing type and width |

At a fixed cutoff the plane-wave basis changes with the volume, so equations of state need more than the SSSP cutoff: the default doubles it. For cells whose shape or internal coordinates change under strain, set `calculation` to `relax`; the cell shape (`c/a`) stays that of the input.

## Results on the examples

| | V0 (Å³/atom) | B0 (GPa) | B0' | Lattice constant at V0 (Å) |
|---|---|---|---|---|
| Al, cold smearing 0.02 Ry, 27 × 27 × 27 | 16.473 | 78.1 | 4.67 | 4.039 |
| Al, all-electron PBE reference | 16.480 | 78.1 | | |
| Si, fixed occupations, 21 × 21 × 21 | 20.453 | 88.8 | 4.26 | 5.470 |
| Si, all-electron PBE reference | 20.453 | 88.5 | 4.31 | |

The references are the WIEN2k all-electron PBE equations of state of the Delta test (Lejaeghere et al. 2016). Silicon matches the all-electron volume to 0.01 % and the bulk modulus to 0.3 %; aluminium matches to 0.05 % and 0.1 %. The `pw.x` stress and the fit agree to 0.01 GPa for both. The whole run takes about 6 minutes on one 2-core node (m7i.xlarge, one MPI rank per physical core, two volumes at a time).

## References

- [Quantum ESPRESSO](https://www.quantum-espresso.org) and its [pw.x input documentation](https://www.quantum-espresso.org/Doc/INPUT_PW.html)
- P. Giannozzi et al., QUANTUM ESPRESSO: a modular and open-source software project for quantum simulations of materials, J. Phys.: Condens. Matter 21, 395502 (2009), [doi:10.1088/0953-8984/21/39/395502](https://doi.org/10.1088/0953-8984/21/39/395502)
- P. Giannozzi et al., Advanced capabilities for materials modelling with Quantum ESPRESSO, J. Phys.: Condens. Matter 29, 465901 (2017), [doi:10.1088/1361-648X/aa8f79](https://doi.org/10.1088/1361-648X/aa8f79)
- G. Prandini, A. Marrazzo, I. E. Castelli, N. Mounet and N. Marzari, Precision and efficiency in solid-state pseudopotential calculations, npj Comput. Mater. 4, 72 (2018), [doi:10.1038/s41524-018-0127-2](https://doi.org/10.1038/s41524-018-0127-2)
- SSSP on the [Materials Cloud Archive](https://archive.materialscloud.org/record/2023.65) (record CC BY 4.0; each pseudopotential family keeps its own license, listed in the record's LICENSE.txt). The workflow downloads the files at run time and does not redistribute them.
- F. Birch, Finite elastic strain of cubic crystals, Phys. Rev. 71, 809 (1947), [doi:10.1103/PhysRev.71.809](https://doi.org/10.1103/PhysRev.71.809)
- K. Lejaeghere et al., Reproducibility in density functional theory calculations of solids, Science 351, aad3000 (2016), [doi:10.1126/science.aad3000](https://doi.org/10.1126/science.aad3000)

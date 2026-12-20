# W-86 · QE Bands and DOS

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/qe-bands-and-dos-528580?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Band structure, total and projected DOS and the band gap with its k-points for every structure in a folder, with Quantum ESPRESSO.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Give a folder of periodic structures. The workflow standardises each one with SeeK-path (primitive cell and band path), downloads the SSSP 1.3.0 PBE pseudopotentials it needs from the Materials Cloud Archive and runs the Quantum ESPRESSO 7.6 chain for every structure in parallel: a `pw.x` scf, an nscf on a denser mesh with optimized tetrahedra, `dos.x` and `projwfc.x`, then a `pw.x` bands run along the path and `bands.x`. The report gives the band gap (direct or indirect, with the k-points of the band edges, from the path and from the uniform mesh), the Fermi level of metals from the dense nscf, plots and CSV data. The workflow has 3 tasks.

## Pipeline

```
setup    read structures, SeeK-path cell and path, meshes, fetch SSSP pseudopotentials   ──► pseudos/, specs/, results/setup.json
chains   [map] scf → nscf (tetrahedra) → dos.x, projwfc.x → bands → bands.x per structure ──► runs/<slot>/
report   band gaps, band and DOS/PDOS plots, CSV files                                     ──► results/report.html, gaps.json, bands_dos.png, bands.csv, dos.csv, pdos.csv
```

## Inputs / Outputs

- `structures/`: CIF, POSCAR, extended XYZ or pw.x input (`.pwi`) files, up to 10 atoms and 52 valence electrons in the primitive cell (larger ones are skipped and listed in the report). Each cell is replaced by its SeeK-path standardised primitive cell, so the path labels land in the right places. An optional `<name>.json` next to a structure sets its own `occupations`, `smearing` and `degauss` for the scf and bands runs. Set `occupations` to `fixed` for semiconductors and insulators, globally or per structure; smearing is for metals. The examples are silicon (diamond, with `Si.json` setting fixed occupations) and aluminium (fcc), at their experimental lattice constants.
- `results/gaps.json`: per structure, metal or not, the gap and its type, the valence-band maximum and conduction-band minimum with their k-points (crystal coordinates and place on the path), the smallest direct gap, the gap on the uniform mesh, the Fermi energy from the scf and from the nscf, cutoffs, meshes, bands, the projwfc spilling parameter, spurious eigenvalues dropped from an unconverged diagonalization, and the time of every step.
- `results/bands_dos.png` and `results/report.html`: the bands along the path next to the total DOS and the PDOS per element and orbital, with energies from the valence-band maximum (insulators) or the Fermi level (metals).
- `results/bands.csv`, `dos.csv`, `pdos.csv`: band energies along the path, total and integrated DOS, PDOS per element and orbital.
- `runs/`: every input and output of the chain, the nscf and bands XML data files and the `dos.x`, `projwfc.x` and `bands.x` files. Wavefunctions and charge density are not kept. A structure whose chain fails is listed in the report; the others still finish.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `library` | `efficiency` | SSSP 1.3.0 PBE library: `efficiency` or `precision` |
| `ecutwfc` | `sssp` | Wavefunction cutoff (Ry): a number, or `sssp*F` for F times the largest SSSP cutoff of the structure's elements |
| `dual` | `auto` | `ecutrho / ecutwfc`; `auto` takes the largest SSSP ratio of the structure's elements |
| `kspacing` | 0.15 | scf k-point spacing (1/Å, 2π included) |
| `nscf_kspacing` | 0.08 | Spacing of the denser nscf mesh for the DOS, the PDOS and the Fermi level |
| `path_step` | 0.025 | Distance between k-points along the band path (1/Å) |
| `empty_bands` | 8 | Bands computed above the occupied ones in the nscf and bands runs |
| `occupations` | `smearing` | scf and bands occupations: `smearing` for metals, `fixed` for semiconductors and insulators; a `<name>.json` overrides it per structure. The nscf always uses optimized tetrahedra |
| `smearing`, `degauss` | `mv`, 0.02 Ry | scf smearing type and width |

## Results on the examples

| | Gap (eV) | Band edges | Fermi level (eV) |
|---|---|---|---|
| Si, fixed occupations, scf 14 × 14 × 14, nscf 26 × 26 × 26 | 0.574, indirect | VBM at Γ, CBM at 0.84 of Γ–X; smallest direct gap 2.563 eV at Γ | |
| Si, all-electron PBE reference | 0.57 | | |
| Si, experiment | 1.17 | | |
| Al, cold smearing 0.02 Ry, scf 18 × 18 × 18, nscf 34 × 34 × 34 | metal | | 7.854 (nscf, tetrahedra); 7.834 from the scf |

The silicon gap matches the all-electron PBE value at the experimental geometry (Tran and Blaha 2017) to 0.004 eV, and the gap on the uniform mesh agrees with the path. PBE puts the gap at about half the measured 1.17 eV, as semilocal functionals do for semiconductors; use a hybrid functional or DFT+U for quantitative gaps. Both cutoffs are the SSSP efficiency values (30/240 Ry). The whole run takes 7 minutes on one m7i.xlarge node (2 physical cores), two structures at a time with two MPI ranks (k-point pools) each.

Larger cells take longer: wurtzite ZnO (4 atoms, 52 valence electrons, 50/400 Ry) took 16 minutes alone on the node and 27 minutes next to 10-atom corundum Al2O3, which took 27 minutes too, with direct PBE gaps of 0.80 and 6.23 eV at Γ. Those two set the size limit and the 60-minute walltime per structure.

## References

- [Quantum ESPRESSO](https://www.quantum-espresso.org) and its input documentation for [pw.x](https://www.quantum-espresso.org/Doc/INPUT_PW.html), [dos.x](https://www.quantum-espresso.org/Doc/INPUT_DOS.html), [projwfc.x](https://www.quantum-espresso.org/Doc/INPUT_PROJWFC.html) and [bands.x](https://www.quantum-espresso.org/Doc/INPUT_BANDS.html)
- P. Giannozzi et al., QUANTUM ESPRESSO: a modular and open-source software project for quantum simulations of materials, J. Phys.: Condens. Matter 21, 395502 (2009), [doi:10.1088/0953-8984/21/39/395502](https://doi.org/10.1088/0953-8984/21/39/395502)
- P. Giannozzi et al., Advanced capabilities for materials modelling with Quantum ESPRESSO, J. Phys.: Condens. Matter 29, 465901 (2017), [doi:10.1088/1361-648X/aa8f79](https://doi.org/10.1088/1361-648X/aa8f79)
- G. Prandini, A. Marrazzo, I. E. Castelli, N. Mounet and N. Marzari, Precision and efficiency in solid-state pseudopotential calculations, npj Comput. Mater. 4, 72 (2018), [doi:10.1038/s41524-018-0127-2](https://doi.org/10.1038/s41524-018-0127-2)
- SSSP on the [Materials Cloud Archive](https://archive.materialscloud.org/record/2023.65) (record CC BY 4.0; each pseudopotential family keeps its own license, listed in the record's LICENSE.txt). The workflow downloads the files at run time and does not redistribute them.
- Y. Hinuma, G. Pizzi, Y. Kumagai, F. Oba and I. Tanaka, Band structure diagram paths based on crystallography, Comput. Mater. Sci. 128, 140 (2017), [doi:10.1016/j.commatsci.2016.10.015](https://doi.org/10.1016/j.commatsci.2016.10.015), and [SeeK-path](https://github.com/materialscloud-org/seekpath)
- M. Kawamura, Y. Gohda and S. Tsuneyuki, Improved tetrahedron method for the Brillouin-zone integration applicable to response functions, Phys. Rev. B 89, 094515 (2014), [doi:10.1103/PhysRevB.89.094515](https://doi.org/10.1103/PhysRevB.89.094515)
- F. Tran and P. Blaha, Importance of the kinetic energy density for band gap calculations in solids with density functional theory, J. Phys. Chem. A 121, 3318 (2017), [doi:10.1021/acs.jpca.7b02882](https://doi.org/10.1021/acs.jpca.7b02882)

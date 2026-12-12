# W-62 · Phonons

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/phonons-16108a?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Harmonic phonon band structure, DOS and thermal properties from a machine-learned force field.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

A native port of atomate2's force-field `PhononMaker`. The structure is relaxed with MACE-MP-0 (or another force field), phonopy builds a supercell and its symmetry-reduced displacements, every displaced supercell gets its forces as its own parallel task, and phonopy turns the forces into a band structure, a DOS and the free energy, entropy and heat capacity from 0 to 1000 K. Non-analytical (LO-TO) corrections are not applied. The workflow has 5 tasks.

## Pipeline

```
relax          tight relax (fmax 1e-5) + unit-cell static     ──► results/relaxed.json, unit_static.json
displacements  supercell matrix + phonopy displacements       ──► supercells/d000.json ..., results/phonon_setup.json
static [map]   forces on each displaced supercell             ──► statics/d000/forces.json ...
postprocess    force constants, bands, DOS, thermal (phonopy) ──► results/phonopy/, thermal.csv, summary.json
report         band structure, DOS, F/S/Cv vs T               ──► results/report.html
```

## Inputs / Outputs

- `structure`: any pymatgen-readable cell (CIF, POSCAR, pymatgen JSON). The example is the 2-atom primitive cell of Si.
- `results/phonopy/`: `phonopy.yaml` with force constants, band and DOS yaml and PDF plots, and the atomate2 `PhononBSDOSDoc` as `phonon_doc.json`.
- `results/thermal.csv`: `T_K, F_kJ_mol, S_J_K_mol, Cv_J_K_mol, U_kJ_mol`, per formula unit.
- `results/summary.json`: supercell, number of displacements, imaginary modes, frequency range, zero-point energy and F, S, Cv at 300 K.
- `results/report.html`: the band structure with the DOS, thermal plots and tables.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `structure` | `examples/Si.cif` | CIF, POSCAR or pymatgen JSON |
| `force_field` | `MACE-MP-0` | MACE-MP-0, MACE-MPA-0, MACE-MP-0b3, CHGNet, MatPES-PBE or MatPES-r2SCAN |
| `fmax` | 1e-5 | Force threshold for the relax (eV/Å); a relax that does not converge stops the run |
| `min_length` | 10 | Minimum supercell length (Å); atomate2 uses 20 |
| `prefer_90_degrees` | false | Right-angle supercell; atomate2 uses true, which gives 360 atoms for the Si example |
| `displacement` | 0.01 | Phonopy displacement amplitude (Å) |

The supercell is built from the relaxed cell, so its size can change with the force field. CHGNet is the legacy `chgnet` 0.3.0 model trained on MPtrj.

## References

- [atomate2](https://github.com/materialsproject/atomate2) (`atomate2/forcefields/flows/phonons.py`) and its paper: Ganose et al., [Digital Discovery 4, 1944 (2025)](https://doi.org/10.1039/D5DD00019J)
- [phonopy](https://phonopy.github.io/phonopy/): Togo and Tanaka, [Scr. Mater. 108, 1 (2015)](https://doi.org/10.1016/j.scriptamat.2015.07.021)
- [SeeK-path](https://github.com/giovannipizzi/seekpath) band paths: Hinuma et al., [Comput. Mater. Sci. 128, 140 (2017)](https://doi.org/10.1016/j.commatsci.2016.10.015)
- MACE-MP-0: Batatia et al., [arXiv:2401.00096](https://arxiv.org/abs/2401.00096)
- [pymatgen](https://pymatgen.org/)

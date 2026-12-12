# W-64 · Quasi-Harmonic Approximation

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/quasi-harmonic-approximation-eba2ea?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Thermal expansion, Gibbs free energy and bulk modulus against temperature from a machine-learned force field.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

A native port of atomate2's `ForceFieldQhaMaker`. The structure is relaxed with MACE-MP-0 (or another force field) and strained isotropically, each volume gets a fixed-volume relax, phonopy displaces one shared supercell per volume, every displaced supercell gets its forces as its own parallel task, and phonopy's QHA fits the free energy of all volumes at each temperature. Electronic free energy is not included. Any relax that does not converge stops the run. The workflow has 7 tasks.

## Pipeline

```
relax          tight relax (fmax 1e-5)                          ──► results/relaxed.json
volumes        strained cells, fixed-volume relax, energies     ──► results/volumes.json
displacements  one supercell matrix + phonopy displacements     ──► supercells/v00_d000.json ..., results/phonon_setup.json
static [map]   forces on each displaced supercell               ──► statics/v00_d000/forces.json ...
phonons        force constants and thermal properties per volume ──► results/phonon_runs/, phonon_volumes.csv
qha            phonopy QHA                                      ──► results/qha_files/, qha.csv, summary.json
report         F(V), V, α, B, Cp, G, γ against T                ──► results/report.html
```

## Inputs / Outputs

- `structure`: any pymatgen-readable cell (CIF, POSCAR, pymatgen JSON). The example is the 2-atom primitive cell of Si.
- `results/phonon_volumes.csv`: per volume, the strain, volume, energy, imaginary modes, frequency range and F_vib at 300 K.
- `results/qha.csv`: `T_K, V_A3_per_fu, alphaV_1e-6_per_K, G_eV_per_fu, B_GPa, Cp_J_K_mol, gamma`. α is volumetric.
- `results/qha_files/`: the atomate2 `PhononQHADoc` as `qha_doc.json`, and phonopy's QHA `.dat` files and PDF plots.
- `results/summary.json`: volumes in the fit, static-lattice B and the values at 0 K and 300 K.
- `results/report.html`: F(V) curves, the temperature plots and tables.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `structure` | `examples/Si.cif` | CIF, POSCAR or pymatgen JSON |
| `force_field` | `MACE-MP-0` | MACE-MP-0, MACE-MPA-0, MACE-MP-0b3, CHGNet, MatPES-PBE or MatPES-r2SCAN |
| `max_strain` | 0.05 | Linear strains from -0.05 to 0.05 |
| `number_of_frames` | 6 | Strained cells besides the relaxed one |
| `min_length` | 10 | Minimum supercell length (Å); atomate2 uses 20 |
| `prefer_90_degrees` | false | Right-angle supercell; atomate2 uses true, which gives 360 atoms for the Si example |
| `eos_type` | `vinet` | `vinet`, `birch_murnaghan` or `murnaghan` |
| `pressure` | 0 | Pressure (GPa) |
| `ignore_imaginary_modes` | false | Keep volumes with imaginary modes in the fit |

The fit needs at least 4 volumes without imaginary modes. CHGNet is the legacy `chgnet` 0.3.0 model trained on MPtrj.

## References

- [atomate2](https://github.com/materialsproject/atomate2) (`atomate2/forcefields/flows/qha.py`) and its paper: Ganose et al., [Digital Discovery 4, 1944 (2025)](https://doi.org/10.1039/D5DD00019J)
- [phonopy](https://phonopy.github.io/phonopy/) and its [QHA](https://phonopy.github.io/phonopy/qha.html): Togo and Tanaka, [Scr. Mater. 108, 1 (2015)](https://doi.org/10.1016/j.scriptamat.2015.07.021); Togo et al., [Phys. Rev. B 81, 174301 (2010)](https://doi.org/10.1103/PhysRevB.81.174301)
- Vinet equation of state: Vinet et al., [Phys. Rev. B 35, 1945 (1987)](https://doi.org/10.1103/PhysRevB.35.1945)
- MACE-MP-0: Batatia et al., [arXiv:2401.00096](https://arxiv.org/abs/2401.00096)
- [pymatgen](https://pymatgen.org/)

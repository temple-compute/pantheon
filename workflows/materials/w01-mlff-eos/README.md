# W-60 · Equation of State

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/equation-of-state-14b486?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Energy-volume curve, equilibrium volume and bulk modulus of a crystal from a machine-learned force field.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

A native port of atomate2's `ForceFieldEosMaker` (atomate2 0.1.8). The input cell is relaxed, strained isotropically to a set of volumes, and relaxed at each fixed volume in parallel. atomate2's `PostProcessEosEnergy` fits the relaxed cell and the strained volumes (7 points by default) to five EOS models (pymatgen). The initial relax uses atomate2's default force threshold (0.1 eV/Å), and any relax that does not converge stops the run. MACE-MP-0 is the default force field and runs on CPU. The workflow has 5 tasks.

## Pipeline

```
relax       full relax of positions and cell        ──► results/relaxed.json, initial_relax.json
volumes     linear strains of the relaxed cell      ──► strained/v00.json ... v05.json
eos_relax   [map] fixed-volume relax per strain     ──► eos_relaxes/v00/relax.json ...
fit         EOS fit, five models                    ──► results/eos.json, eos_points.csv, eos_curve.csv, eos_fits.csv
report      E-V curve, residuals, model table       ──► results/report.html
```

## Inputs / Outputs

- `structure`: any pymatgen-readable cell (CIF, POSCAR, pymatgen JSON). Examples: `examples/Si.cif` (2 atoms, default) and `examples/Cu.cif` (1 atom).
- `results/eos.json`: Birch-Murnaghan V0, E0, B0 (GPa) and B′, the relaxed cell's V0 and E0, and all five models.
- `results/eos_points.csv`: volume, linear strain, energy and Birch-Murnaghan residual per point.
- `results/eos_fits.csv`: V0, E0, B0 and B′ for Murnaghan, Birch, Birch-Murnaghan, Poirier-Tarantola and Vinet.
- `results/report.html`: the E-V plot with the fitted curve, the fit residuals and both tables.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `structure` | `examples/Si.cif` | CIF, POSCAR or pymatgen JSON |
| `force_field` | `MACE-MP-0` | MACE-MP-0, MACE-MPA-0, MACE-MP-0b3, CHGNet, MatPES-PBE or MatPES-r2SCAN |
| `max_strain` | 0.05 | Linear strains from -0.05 to 0.05 |
| `number_of_frames` | 6 | Strained cells besides the relaxed one (at least 4) |

CHGNet loads the legacy `chgnet` package weights (CHGNet 0.3.0, MPtrj), not MatPES CHGNet.

## References

- [atomate2](https://github.com/materialsproject/atomate2) (`forcefields/flows/eos.py`, `common/jobs/eos.py`) and its [paper](https://doi.org/10.1039/D5DD00019J)
- [pymatgen EOS module](https://pymatgen.org/pymatgen.analysis.html#module-pymatgen.analysis.eos)
- [MACE-MP-0: a foundation model for atomistic materials chemistry (arXiv:2401.00096)](https://arxiv.org/abs/2401.00096) and [mace-foundations](https://github.com/ACEsuit/mace-foundations)
- F. Birch, Finite elastic strain of cubic crystals, Phys. Rev. 71, 809 (1947), [doi:10.1103/PhysRev.71.809](https://doi.org/10.1103/PhysRev.71.809)
- P. Vinet et al., Universal features of the equation of state of solids, J. Phys.: Condens. Matter 1, 1941 (1989), [doi:10.1088/0953-8984/1/11/002](https://doi.org/10.1088/0953-8984/1/11/002)

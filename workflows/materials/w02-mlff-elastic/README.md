# W-61 · Elastic Tensor

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/elastic-tensor-d8a0c2?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Full 6×6 elastic tensor, bulk and shear moduli and mechanical stability of a crystal from a machine-learned potential.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

A native port of the force-field `ElasticMaker` from [atomate2](https://github.com/materialsproject/atomate2) 0.1.8: a tight relaxation gives the zero-stress cell, then each symmetry-reduced strain is relaxed at fixed cell in parallel. atomate2's `fit_elastic_tensor` fits the stresses to the second-order tensor and derives the Voigt, Reuss and Hill moduli. MACE-MP-0 is the default force field. The workflow has 5 tasks.

## Pipeline

```
relax    cell + ion relax with fixed symmetry          ──► results/relaxed.json, equilibrium.json
deform   symmetry-reduced strain set                   ──► deformed/ (one structure per strain)
strain   [map] fixed-cell relax per deformation        ──► strains/<slot>/stress.json
fit      finite-difference fit, derived moduli         ──► results/elastic.json, elastic_tensor.csv, fit_points.csv, summary.json
report   tensor grid, stress-strain plot, moduli       ──► results/report.html
```

## Inputs / Outputs

- `structure`: any pymatgen-readable structure (CIF, POSCAR, pymatgen JSON). A conventional cell gives the fewest deformations. The example is the 8-atom Si cell.
- `results/elastic_tensor.csv`: the 6×6 tensor in GPa, IEEE convention, Voigt order xx, yy, zz, yz, xz, xy.
- `results/summary.json`: C11, C12, C44, K and G (Voigt, Reuss, Hill), Young's modulus, Poisson ratio, universal anisotropy, the smallest eigenvalue of C and `stable` (C positive definite).
- `results/elastic.json`: atomate2's `ElasticDocument`, with the fitting data.
- `results/fit_points.csv`: strain and stress for every fit point after symmetry expansion.
- `results/report.html`: the moduli, the tensor and stress against strain per component.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `structure` | `examples/Si.cif` | CIF, POSCAR or pymatgen JSON |
| `force_field` | `MACE-MP-0` | MACE-MP-0, MACE-MPA-0, MACE-MP-0b3, CHGNet (0.3.0 MPtrj weights from the `chgnet` package), MatPES-PBE or MatPES-r2SCAN |
| `fmax` | 1e-5 | Force threshold for all relaxes (eV/Å); a relax that does not converge stops the run |
| `max_strain` | 0.01 | Largest strain per Voigt component |
| `n_strains` | 5 | Strains per component from -max to +max; the zero strain is dropped |
| `symprec` | 0.1 | Symmetry tolerance for reducing and expanding the strains (Å) |

## References

- [atomate2](https://github.com/materialsproject/atomate2) and its paper: Ganose et al., [Atomate2: modular workflows for materials science](https://doi.org/10.1039/D5DD00019J), Digital Discovery (2025)
- de Jong et al., [Charting the complete elastic properties of inorganic crystalline compounds](https://doi.org/10.1038/sdata.2015.9), Scientific Data 2, 150009 (2015)
- Mouhat and Coudert, [Necessary and sufficient elastic stability conditions in various crystal systems](https://doi.org/10.1103/PhysRevB.90.224104), Phys. Rev. B 90, 224104 (2014)
- Batatia et al., [A foundation model for atomistic materials chemistry](https://arxiv.org/abs/2401.00096) (MACE-MP-0)
- [pymatgen elasticity module](https://pymatgen.org/pymatgen.analysis.elasticity.html)

# W-65 · MPMorph Amorphous Structures

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/mpmorph-amorphous-structures-d504cf?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Amorphous cells from a composition: random packing, equilibrium volume from NVT MD, melt and quench with a machine-learned force field.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

A native port of atomate2's `MPMorphMLFFMDMaker` (atomate2 0.1.8). Packmol packs a random cell of the composition, NVT molecular dynamics runs in parallel on a grid of five volumes, and atomate2's `MPMorphPVPostProcess` fits a Birch-Murnaghan P(V) curve to find the equilibrium volume V0. If the grid pressures do not change sign around V0, extra MDs run one grid step past the edge, at most three, and the run stops if V0 is still not bracketed. A production MD at V0 is then quenched, fast (two relaxes and a static) or slow (stepwise NVT holds). MACE-MP-0 is the default force field and runs on CPU. The workflow has 6 tasks.

## Pipeline

```
pack        Packmol cell, volume grid, warm-up static      ──► results/packed.json, volume_grid/s0.json ... s4.json
eq_md       [map] NVT MD per volume                         ──► eq_runs/s0/md.json, thermo.csv ...
fit_volume  P-V fit, extra MDs if V0 is off the grid        ──► results/equilibrium.json, pv_fit.json, pv_points.csv
production  NVT MD at V0                                    ──► results/production.xyz, production_thermo.csv, rdf_liquid.csv
quench      fast or slow quench                             ──► results/quenched.cif, quench.json, rdf_quenched.csv
report      P-V fit, energy and temperature traces, RDFs    ──► results/report.html, summary.csv
```

## Inputs / Outputs

- `composition`: a formula such as `Si` or `SiO2`. The default is a 32-atom Si cell.
- `results/quenched.cif`: the amorphous cell (also as pymatgen JSON in `quenched.json`).
- `results/pv_fit.json`: V0, B0, B′, the grid range and whether V0 was bracketed.
- `results/production.xyz`: every 10th production frame (extended XYZ).
- `results/summary.csv`: V0 per atom, density at V0, B0, amorphous density and energy per atom.
- `results/report.html`: the P-V fit, the production energy and temperature, and liquid and amorphous g(r).

Differences from atomate2 (defaults in brackets):
- Each volume's pressure is the mean over the second half of its MD (atomate2 takes the final frame). An MD that blows up (non-finite values, mean T above twice the target, mean pressure above 10⁴ kbar or atoms closer than 0.5 Å) stops the run.
- Five grid volumes (three) and at most three extra MDs (20). V0 counts as bracketed only when the pressures change sign; each extra MD goes one grid step past the edge (atomate2 adds a 0.5 linear strain, which can reach 1/8 of the volume), and a strain that shrinks the cell below 0.3 of its length stops the run.
- MACE models run MD in float32; the quench relaxes and static stay in float64.
- `target_atoms` 32 (100), `max_strain` 0.1 (`initial_strain` 0.2), `n_steps_convergence` 300 (5000), `vol_per_atom` given (Materials Project lookup).

The slow quench starts at 3000 K whatever `temperature_K` is, as in atomate2, and its energy is the last frame of the 1000 K hold (`amorphous_E_temperature_K` in `summary.csv`). Quench relaxes use atomate2's default force threshold (0.1 eV/Å, 500 steps); `quench.json` shows whether each converged.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `composition` | `Si` | Formula of the cell |
| `target_atoms` | 32 | Atoms in the cell, rounded up to whole formula units |
| `vol_per_atom` | 20 | Starting volume per atom (Å³) |
| `force_field` | `MACE-MP-0` | MACE-MP-0, MACE-MPA-0, MACE-MP-0b3, CHGNet, MatPES-PBE or MatPES-r2SCAN |
| `temperature_K` | 3000 | Temperature of the volume MDs and the production run (K) |
| `max_strain` | 0.1 | Five linear strains from -0.1 to 0.1 around the packed cell |
| `n_steps_convergence` | 300 | Steps per volume MD (2 fs, 0.5 fs with H) |
| `n_steps_production` | 1000 | Production MD steps |
| `quench_mode` | `fast` | `fast`: relax, relax, static. `slow`: NVT holds at 3000, 2500, 2000, 1500 and 1000 K |
| `quench_n_steps` | 1000 | Steps per slow-quench hold |

Step and atom limits keep a 32-atom cell inside the 2 h CPU walltime.

CHGNet loads the legacy `chgnet` package weights (CHGNet 0.3.0, MPtrj), not MatPES CHGNet.

## References

- [atomate2](https://github.com/materialsproject/atomate2) (`forcefields/flows/mpmorph.py`, `common/flows/mpmorph.py`) and its [paper](https://doi.org/10.1039/D5DD00019J)
- [MPMorph](https://github.com/materialsproject/mpmorph)
- M. Aykol et al., Thermodynamic limit for synthesis of metastable inorganic materials, Sci. Adv. 4, eaaq0148 (2018), [doi:10.1126/sciadv.aaq0148](https://doi.org/10.1126/sciadv.aaq0148)
- L. Martínez et al., Packmol: a package for building initial configurations for molecular dynamics simulations, J. Comput. Chem. 30, 2157 (2009), [doi:10.1002/jcc.21224](https://doi.org/10.1002/jcc.21224)
- [MACE-MP-0: a foundation model for atomistic materials chemistry (arXiv:2401.00096)](https://arxiv.org/abs/2401.00096)
- F. Birch, Finite elastic strain of cubic crystals, Phys. Rev. 71, 809 (1947), [doi:10.1103/PhysRev.71.809](https://doi.org/10.1103/PhysRev.71.809)

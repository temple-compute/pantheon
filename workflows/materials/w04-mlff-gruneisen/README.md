# W-63 · Grüneisen Parameters

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/gruneisen-parameters-9c7a8f?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Mode Grüneisen parameters from phonons at three volumes with a machine-learned force field.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

A native port of atomate2's force-field `GruneisenMaker`. The structure is relaxed with MACE-MP-0 (or another force field), expanded and shrunk by 1 % in volume and relaxed again at fixed volume. Phonopy builds one supercell and its displacements for all three volumes, every displaced supercell gets its forces as its own parallel task, and phonopy turns the three sets of phonons into mode Grüneisen parameters on a q-point mesh and along the band path. pymatgen gives the C_v-weighted mean γ at 300 K, the RMS γ and the Slack thermal conductivity. Any relax that does not converge stops the run. The workflow has 6 tasks.

## Pipeline

```
relax          tight relax (fmax 1e-5)                                ──► results/relaxed.json
volumes        V0 × (1 ± 1 %), fixed-volume relaxes, space-group check,
               phonopy displacements for all three volumes            ──► supercells/ground_d000.json ..., results/gruneisen_setup.json
static [map]   forces on each displaced supercell                     ──► statics/ground_d000/forces.json ...
postprocess    force constants, bands and DOS per volume (phonopy)    ──► results/phonopy/{ground,plus,minus}/
gruneisen      mode Grüneisen parameters (phonopy)                    ──► results/gruneisen_files/, volumes.csv, modes.csv, summary.json
report         Grüneisen bands, γ against frequency, tables           ──► results/report.html
```

## Inputs / Outputs

- `structure`: any pymatgen-readable cell (CIF, POSCAR, pymatgen JSON). The example is the 2-atom primitive cell of Si.
- `results/phonopy/<volume>/`: `<volume>_phonopy.yaml` with force constants, band and DOS yaml and PDF plots, and the atomate2 `PhononBSDOSDoc` as `phonon_doc.json`.
- `results/gruneisen_files/`: `gruneisen_mesh.yaml`, `gruneisen_band.yaml`, atomate2's PDF plots and the `GruneisenParameterDocument` as `gruneisen_doc.json`.
- `results/volumes.csv`: volume, energy, displacements, imaginary modes and frequency range for V0, V+ and V-.
- `results/modes.csv`: `qx, qy, qz, multiplicity, band, frequency_THz, gamma` on the mesh. `gamma` is empty for the acoustic modes at Γ, where it is 0/0.
- `results/summary.json`: mean γ at 300 K (`mean_gruneisen_300K`), RMS γ at the acoustic Debye temperature (`average_gruneisen`, atomate2's field), Slack thermal conductivity, acoustic Debye temperature, γ range without the acoustic modes at Γ, supercell and imaginary modes.
- `results/report.html`: the Grüneisen band structure, γ against frequency and the tables.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `structure` | `examples/Si.cif` | CIF, POSCAR or pymatgen JSON |
| `force_field` | `MACE-MP-0` | MACE-MP-0, MACE-MPA-0, MACE-MP-0b3, CHGNet, MatPES-PBE or MatPES-r2SCAN |
| `fmax` | 1e-5 | Force threshold for all relaxes (eV/Å) |
| `perc_vol` | 0.01 | Volume change as a fraction of V0 |
| `min_length` | 10 | Minimum supercell length (Å); atomate2 uses 20 |
| `prefer_90_degrees` | false | Right-angle supercell; atomate2 uses true, which gives 360 atoms for the Si example |
| `displacement` | 0.01 | Phonopy displacement amplitude (Å) |
| `mesh` | 7000 | q-points per reciprocal atom for the mesh |

The supercell is built from the relaxed V0 cell and used for all three volumes. The run stops if the three volumes do not share a space group. CHGNet is the legacy `chgnet` 0.3.0 model trained on MPtrj.

## References

- [atomate2](https://github.com/materialsproject/atomate2) (`atomate2/forcefields/flows/gruneisen.py`) and its paper: Ganose et al., [Digital Discovery 4, 1944 (2025)](https://doi.org/10.1039/D5DD00019J)
- [phonopy](https://phonopy.github.io/phonopy/) and its [Grüneisen parameter guide](https://phonopy.github.io/phonopy/gruneisen.html): Togo and Tanaka, [Scr. Mater. 108, 1 (2015)](https://doi.org/10.1016/j.scriptamat.2015.07.021)
- [SeeK-path](https://github.com/giovannipizzi/seekpath) band paths: Hinuma et al., [Comput. Mater. Sci. 128, 140 (2017)](https://doi.org/10.1016/j.commatsci.2016.10.015)
- MACE-MP-0: Batatia et al., [arXiv:2401.00096](https://arxiv.org/abs/2401.00096)
- [pymatgen](https://pymatgen.org/)

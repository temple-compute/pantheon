# W-67 · Relax and Stability Screen

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/relax-and-stability-screen-1353c1?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Relax a library of structures with a machine-learned potential and rank them by energy above the convex hull.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Relaxes every structure of one chemical system with the [atomate2](https://github.com/materialsproject/atomate2) force-field relax and static jobs, one parallel task per structure, then builds the convex hull with [pymatgen](https://pymatgen.org/) from the library plus elemental references relaxed with the same potential. Formation energies and energies above the hull use raw force-field energies, with no Materials Project corrections. MACE-MP-0 is the default; CHGNet runs the bundled CHGNet 0.3.0 (MPtrj) weights. The workflow has 4 tasks.

## Pipeline

```
references  relax + static of the elemental references, stage structures  ──► results/references.json, library/
relax       [map] relax + static per structure                            ──► relaxed/<name>/result.json, <name>.cif
hull        phase diagram, formation energy, energy above hull            ──► results/screen.csv, results/hull.json
report      hull plot, energy above hull, table                           ──► results/report.html
```

## Inputs / Outputs

- `structures`: a folder of structures, one per file (CIF, POSCAR or pymatgen JSON). The example holds 10 Al-Ni cells: B2, L1₀, B1 and B3 AlNi, L1₂ and D0₃ AlNi₃ and Al₃Ni, C1 Al₂Ni and D5₁₃ Al₃Ni₂.
- `references`: one ground-state cell per element (example: fcc Al and fcc Ni). The run stops if an element has no reference or a reference relax does not converge.
- `relaxed/<name>/`: the relaxed structure as CIF and its energies.
- `results/screen.csv`: per structure the space group before and after the relax, volume change, relax steps, E/atom, formation energy, energy above hull and whether it is on the hull. A structure whose relax did not converge keeps its row with `converged` False, is left out of the hull and has no formation energy.
- `results/report.html`: the hull plot (binary systems), energy above hull per structure and the table.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `structures` | `examples/structures/` | Folder of CIF, POSCAR or pymatgen JSON files |
| `references` | `examples/references/` | Elemental reference structures |
| `force_field` | `MACE-MP-0` | MACE-MP-0, MACE-MPA-0, MACE-MP-0b3, CHGNet, MatPES-PBE or MatPES-r2SCAN |
| `fmax` | 0.1 | Force threshold (eV/Å), FIRE with cell relaxation |
| `steps` | 500 | Maximum relax steps |

## References

- [atomate2](https://github.com/materialsproject/atomate2) (`atomate2.forcefields.jobs`) and its paper: [Ganose et al., Digital Discovery 2025](https://doi.org/10.1039/D5DD00019J)
- [pymatgen phase diagrams](https://pymatgen.org/pymatgen.analysis.html#module-pymatgen.analysis.phase_diagram): [Ong et al., Comput. Mater. Sci. 2013](https://doi.org/10.1016/j.commatsci.2012.10.028)
- Convex hull stability: [Ong et al., Chem. Mater. 2008](https://doi.org/10.1021/cm702327g)
- MACE-MP-0: [Batatia et al., arXiv:2401.00096](https://arxiv.org/abs/2401.00096)
- CHGNet: [Deng et al., Nat. Mach. Intell. 2023](https://doi.org/10.1038/s42256-023-00716-3)
- TensorNet MatPES: [Kaplan et al., arXiv:2503.04070](https://arxiv.org/abs/2503.04070)
- Matbench Discovery, MLIP stability screening: [Riebesell et al., Nat. Mach. Intell. 2025](https://doi.org/10.1038/s42256-025-01055-1)

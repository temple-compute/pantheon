# W-78 · Battery Cycling Batch

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/battery-cycling-batch-2890af?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Capacity fade, cycle life, coulombic efficiency and dQ/dV for every cell in a folder of Bio-Logic files.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Reads each Bio-Logic `.mpr` cycling file with [Praxis](https://github.com/zmtsikriteas/praxis) (`praxis-sci` 1.0.0, [galvani](https://github.com/echemdata/galvani) underneath) and analyses the cells in parallel: capacity per half-cycle, cycles paired by the cell's first step, coulombic efficiency, retention and fade with Praxis `analyse_cycle_summary`, cycle life to an end-of-life threshold, and Praxis `compute_dqdv` on a uniform voltage grid. Cells that start with a discharge (anodes and other half-cells against Li or Na) get the efficiency the right way round. The workflow has 2 tasks.

## Pipeline

```
analyse  [map] half-cycles, pairing, CE, retention, fade, cycle life, dQ/dV, figure  ──► per_cell/<cell>/
summary  one row per cell, retention of every cell                                  ──► results/cycling_summary.csv, results/retention.png
```

## Inputs / Outputs

- `cells`: a folder of Bio-Logic `.mpr` galvanostatic files (GCPL or MB), one cell per file. The example holds a NiFe layered double hydroxide anode against Na metal (62 cycles) and a Li-ion formation file (2 cycles).
- `per_cell/<cell>/cycles.csv`: per cycle the capacity of the first and second half-cycle (mAh), CE and retention.
- `per_cell/<cell>/cycling.png` and `.svg`: capacity and CE against cycle, and dQ/dV of the reference, middle and last cycles; `summary.json`.
- `results/cycling_summary.csv`: per cell the first step, first-cycle CE, reference and final capacity, retention, fade per cycle, mean CE and cycle life (or "not reached").
- `results/retention.png`: retention of every cell with the end-of-life line.

A last half-cycle under half the median of its direction is dropped as cut short. Capacities are in mAh, as recorded.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `cells` | `examples/cells/` | Folder of `.mpr` cycling files |
| `eol_pct` | 80 | End of life, % of the reference cycle's capacity |
| `skip_formation` | 1 | 1 uses cycle 2 as the reference and leaves cycle 1 out of fade and mean CE |
| `style` | `nature` | Praxis journal style |

## References

- Praxis: [github.com/zmtsikriteas/praxis](https://github.com/zmtsikriteas/praxis) (MIT), `praxis-sci` 1.0.0 on [PyPI](https://pypi.org/project/praxis-sci/1.0.0/)
- galvani 0.5.0: [github.com/echemdata/galvani](https://github.com/echemdata/galvani) (GPL-3.0, installed at run time)
- Coulombic efficiency precision: [Smith et al., J. Electrochem. Soc. 2010](https://doi.org/10.1149/1.3268129)
- Incremental capacity analysis: [Dubarry et al., Electrochem. Solid-State Lett. 2006](https://doi.org/10.1149/1.2221767)
- Example data (CC BY 4.0): NiFe-NO3 LDH anode cycling from Fortunato, [doi:10.5281/zenodo.10889611](https://doi.org/10.5281/zenodo.10889611); `020-formation_CB5.mpr` from the [galvani test data](https://github.com/echemdata/galvani/tree/master/tests/testdata) (SPDX: Chihyu Chen, CC-BY-4.0)

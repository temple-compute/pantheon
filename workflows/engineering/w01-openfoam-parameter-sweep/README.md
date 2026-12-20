# W-89 · OpenFOAM Parameter Sweep

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/openfoam-parameter-sweep-884c0e?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Drag, lift, shedding frequency and pressure drop of the Schäfer-Turek cylinder in a channel at every Reynolds number in parallel, with OpenFOAM.

![Domain: Engineering](https://img.shields.io/badge/domain-engineering-blue)

## Overview

The workflow runs one built-in case, the 2D cylinder-in-a-channel benchmark of Schäfer and Turek (1996), and sweeps its Reynolds number. The case is written from scratch for this workflow: a blockMesh O-grid around the cylinder, a parabolic inflow and `pimpleFoam` from the official ESI OpenFOAM v2606 container (`opencfd/openfoam-run:2606`). One `system/parameters` file holds every value the dictionaries read, so setup writes one case per Reynolds number by editing that file alone. Each case is meshed, checked and solved in parallel; the report reads the `forceCoeffs` and `probes` function object output and compares Re 20 and Re 100 with the published reference intervals. The workflow has 3 tasks.

The pressure difference uses the wall pressure in front of and behind the cylinder. The wall pressure is `zeroGradient`, so a probe on the wall reads the first cell's value, half a cell away; setup instead places probes on the first three interior grid points along the stagnation line on each side, read with `cellPoint`, and the report extrapolates them to the wall. The report also lists the wall-cell value as `dp_cell`.

In this workflow's test runs, PISO mode let the time step grow at Re 20 until the drag settled near 36 instead of 5.58 (Horus run cbf01937); a smaller step gave 5.578 (run 018d7ff6). Setup therefore caps `maxDeltaT` at Δr²/ν of the first cell at the cylinder for every case. This is what was seen on this case, not a general rule.

To run another case, or sweep another value, write a new workflow with the same three steps: `scripts/cylinder.py` is written for this geometry (diameter, channel, mesh keys, probe points, reference checks).

## Pipeline

```
setup   one case per Reynolds number from the template                    ──► cases/re_<Re>/, results/setup.json
solve   [map] blockMesh, checkMesh, pimpleFoam per case (ESI v2606)        ──► runs/re_<Re>/postProcessing, logs, run.txt
report  coefficients per Re, reference checks and plots                    ──► results/report.html, summary.csv, summary.json, sweep.png
```

## Inputs / Outputs

- `case`: the benchmark channel in `examples/cylinder/`. Schemes, solver settings and grading can change; the geometry cannot, because setup writes the inflow, mesh counts, time step cap and probe points for it.
- `results/summary.csv`: per Re: cells, status, regime (steady or periodic), Cd, Cl and the pressure difference of a steady case, or the mean and maximum Cd, maximum Cl, Strouhal number and pressure difference of a periodic one, plus `dp_cell`, run time and mesh quality.
- `results/summary.json`: the same rows, the comparison with Schäfer and Turek at Re 20 and Re 100, and any case that produced no results. At Re 100 the comparison is a guide: FEATFLOW's level-6 maximum lift, 0.9859, is itself outside the 1996 interval.
- `results/report.html` and `results/sweep.png`: drag and Strouhal number against Re and the lift history of every case.
- `runs/re_<Re>/`: the function object files, the parameters, and the first and last lines of each log. Field files are not kept.

A case whose solver fails stays in the table with its status and keeps its logs. A case killed by its time or memory limit is dropped and listed under the cases without results. The other cases still finish.

## Measured results

One run on the defaults (Horus run 9ebe2e39, 14 minutes, 0.06 tokens, one m7i.xlarge):

| Re | Cd (max) | Cl (max) | St | dp | dp_cell | Solver time |
|---|---|---|---|---|---|---|
| 20 | 5.5776 | 0.0108 | | 0.11734 | 0.11676 | 386 s |
| 40 | 4.0341 | -0.0090 | | 0.40871 | 0.40708 | 226 s |
| 60 | 3.5262 | 0.4295 | 0.2748 | 0.88634 | 0.88337 | 277 s |
| 80 | 3.3342 | 0.7990 | 0.2866 | 1.57637 | 1.57193 | 250 s |
| 100 | 3.2455 | 1.0916 | 0.2937 | 2.49686 | 2.49084 | 261 s |

At Re 20 the drag, lift and extrapolated pressure difference are all inside the Schäfer and Turek intervals (5.57-5.59, 0.0104-0.0110, 0.1172-0.1176); the wall-cell value is not. At Re 100 and level 24 only the pressure difference is inside. Each case wrote 6-22 MB, almost all of it the coefficient and probe files written every step.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `re_values` | `20 40 60 80 100` | Reynolds numbers Ubar D / ν, from 1 to 200 (the case is 2D and laminar) |
| `mesh_level` | 24 | Cells per quarter of the cylinder, 8 to 40; every block scales with it (24 gives 8,196 cells) |
| `convective_time` | 120 | End time in units of D / Ubar, up to 300; statistics use the last third |
| `max_co` | 0.5 | Maximum Courant number for the adaptive time step |
| `cores` | 1 | Cores per case; above 1 each case is decomposed with scotch and run with `-parallel` |

## References

- [OpenFOAM v2606 (ESI-OpenCFD)](https://www.openfoam.com) and the [`opencfd/openfoam-run` images](https://hub.docker.com/r/opencfd/openfoam-run)
- H. G. Weller, G. Tabor, H. Jasak and C. Fureby, A tensorial approach to computational continuum mechanics using object-oriented techniques, Comput. Phys. 12, 620 (1998), [doi:10.1063/1.168744](https://doi.org/10.1063/1.168744)
- M. Schäfer and S. Turek, Benchmark computations of laminar flow around a cylinder, in Flow Simulation with High-Performance Computers II, Notes on Numerical Fluid Mechanics 52, 547 (1996), [doi:10.1007/978-3-322-89849-4_39](https://doi.org/10.1007/978-3-322-89849-4_39)
- [FEATFLOW reference values for the 2D benchmark](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html)

# W-89 · OpenFOAM Parameter Sweep

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/openfoam-parameter-sweep-884c0e?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Drag, lift, shedding frequency and pressure drop of a cylinder in a channel at every Reynolds number in parallel, with OpenFOAM.

![Domain: Engineering](https://img.shields.io/badge/domain-engineering-blue)

## Overview

The case is the 2D cylinder-in-a-channel benchmark of Schäfer and Turek (1996), written from scratch for this workflow: a blockMesh O-grid around the cylinder, a parabolic inflow and `pimpleFoam` from the official ESI OpenFOAM v2606 container (`opencfd/openfoam-run:2606`). One `system/parameters` file holds every value the dictionaries read, so setup writes one case per Reynolds number by editing that file alone. Each case is meshed, checked and solved in parallel; the report reads the `forceCoeffs` and `probes` function object output and checks Re 20 and Re 100 against the published reference intervals. The workflow has 3 tasks.

## Pipeline

```
setup   one case per Reynolds number from the template                    ──► cases/re_<Re>/, results/setup.json
solve   [map] blockMesh, checkMesh, pimpleFoam per case (ESI v2606)        ──► runs/re_<Re>/postProcessing, logs, run.txt
report  coefficients per Re, reference checks and plots                    ──► results/report.html, summary.csv, summary.json, sweep.png
```

## Inputs / Outputs

- `case`: an OpenFOAM case whose `system/parameters` holds `Re`, `nu`, `Ubar`, `Um`, `inletProfile`, the mesh counts, `endTime`, `deltaT` and `maxCo`. The default is the benchmark channel in `examples/cylinder/`.
- `results/summary.csv`: per Re: cells, status, regime (steady or periodic), Cd and Cl of a steady case, or the mean and maximum Cd, maximum Cl, Strouhal number and pressure difference of a periodic one, plus run time and mesh quality.
- `results/summary.json`: the same rows, the checks against Schäfer and Turek at Re 20 and Re 100, and any case that produced no results.
- `results/report.html` and `results/sweep.png`: drag and Strouhal number against Re and the lift history of every case.
- `runs/re_<Re>/`: the function object files, the parameters, and the first and last lines of each log. Field files are not kept.

A case that fails keeps its logs and is listed in the report; the other cases still finish.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `re_values` | `20 40 60 80 100` | Reynolds numbers Ubar D / ν, from 1 to 300 |
| `mesh_level` | 24 | Cells per quarter of the cylinder; every block scales with it (24 gives 8,196 cells) |
| `convective_time` | 120 | End time in units of D / Ubar; statistics use the last third |
| `max_co` | 0.5 | Maximum Courant number for the adaptive time step |
| `cores` | 1 | Cores per case; above 1 each case is decomposed with scotch and run with `-parallel` |

## References

- [OpenFOAM v2606 (ESI-OpenCFD)](https://www.openfoam.com) and the [`opencfd/openfoam-run` images](https://hub.docker.com/r/opencfd/openfoam-run)
- H. G. Weller, G. Tabor, H. Jasak and C. Fureby, A tensorial approach to computational continuum mechanics using object-oriented techniques, Comput. Phys. 12, 620 (1998), [doi:10.1063/1.168744](https://doi.org/10.1063/1.168744)
- M. Schäfer and S. Turek, Benchmark computations of laminar flow around a cylinder, in Flow Simulation with High-Performance Computers II, Notes on Numerical Fluid Mechanics 52, 547 (1996), [doi:10.1007/978-3-322-89849-4_39](https://doi.org/10.1007/978-3-322-89849-4_39)
- [FEATFLOW reference values for the 2D benchmark](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html)

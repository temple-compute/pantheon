# W-90 · OpenFOAM Mesh Convergence

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/openfoam-mesh-convergence-58e97b?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Observed order, extrapolated value and grid convergence index of an OpenFOAM case from three or more meshes solved in parallel.

![Domain: Engineering](https://img.shields.io/badge/domain-engineering-blue)

## Overview

The workflow runs one built-in case, the steady 2D cylinder-in-a-channel benchmark of Schäfer and Turek (1996) at Re 20, on several meshes. The case is written from scratch for this workflow and solved with `pimpleFoam` from the official ESI OpenFOAM v2606 container (`opencfd/openfoam-run:2606`). Setup scales every block of the blockMesh O-grid with one mesh level, so the meshes are refined systematically; each level is meshed, checked and solved in parallel. The report applies the procedure of Celik et al. (2008) to the three finest levels for drag, lift and pressure difference, and shows the reference interval next to the extrapolated value. The workflow has 3 tasks.

Three things keep other errors out of the GCI:
- Every level runs with the same time step, the finest level's cap, and the finest level runs once more at half that step. The report shows how much each quantity moved, and adds a note when that is as large as the last refinement step.
- The wall pressures come from three interior grid points on each side of the cylinder, read with `cellPoint` and extrapolated to the wall. A probe on the wall itself would read the first cell's value, a first-order error; the report lists that value as `dp_cell` for comparison.
- Two notes in the report are house rules, not part of the Celik procedure: an observed order outside 1 to 3 (the schemes are second order), and level differences smaller than ten times what the quantity still moved at the end of the run.

To study another case, write a new workflow with the same three steps: `scripts/cylinder.py` is written for this geometry.

## Pipeline

```
setup   one case per mesh level from the template                          ──► cases/level_<n>/, results/setup.json
solve   [map] blockMesh, checkMesh, pimpleFoam per level (ESI v2606)        ──► runs/level_<n>/postProcessing, logs, run.txt
report  observed order, extrapolated value and GCI per quantity             ──► results/report.html, summary.csv, summary.json, convergence.png
```

## Inputs / Outputs

- `case`: the benchmark channel in `examples/cylinder/`. Schemes, solver settings and grading can change; the geometry cannot.
- `results/summary.json`: per quantity (Cd, Cl, Δp): the three finest values, refinement ratios, R, observed order p, extrapolated value, relative errors, GCI on the fine and coarse mesh, the asymptotic-range ratio, notes and the reference interval; the time-step check; the per-level rows and any level left out.
- `results/summary.csv`: per level and for the half-step case: cells, h = (A/N)^(1/2), status, Cd, Cl, Δp, `dp_cell`, how much each quantity still moved over the last tenth of the run, and run time.
- `results/report.html` and `results/convergence.png`: each quantity against h with the extrapolated value, the GCI band and the reference interval.
- `runs/level_<n>/`: the function object files, the parameters, and the first and last lines of each log. Field files are not kept.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `reynolds` | 20 | Reynolds number Ubar D / ν, 1 to 45 (the flow must be steady) |
| `mesh_levels` | `16 24 36` | Cells per quarter of the cylinder, at least three, 8 to 48 (3,672, 8,196 and 18,540 cells) |
| `convective_time` | 30 | End time in units of D / Ubar, up to 200 |
| `max_co` | 0.5 | Maximum Courant number for the adaptive time step |
| `cores` | 1 | Cores per level; above 1 each level is decomposed with scotch and run with `-parallel` |

## References

- [OpenFOAM v2606 (ESI-OpenCFD)](https://www.openfoam.com) and the [`opencfd/openfoam-run` images](https://hub.docker.com/r/opencfd/openfoam-run)
- I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman and P. E. Raad, Procedure for estimation and reporting of uncertainty due to discretization in CFD applications, J. Fluids Eng. 130, 078001 (2008), [doi:10.1115/1.2960953](https://doi.org/10.1115/1.2960953)
- P. J. Roache, Perspective: a method for uniform reporting of grid refinement studies, J. Fluids Eng. 116, 405 (1994), [doi:10.1115/1.2910291](https://doi.org/10.1115/1.2910291)
- [NASA Glenn: Examining spatial (grid) convergence](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html)
- M. Schäfer and S. Turek, Benchmark computations of laminar flow around a cylinder, Notes on Numerical Fluid Mechanics 52, 547 (1996), [doi:10.1007/978-3-322-89849-4_39](https://doi.org/10.1007/978-3-322-89849-4_39)
- H. G. Weller, G. Tabor, H. Jasak and C. Fureby, Comput. Phys. 12, 620 (1998), [doi:10.1063/1.168744](https://doi.org/10.1063/1.168744)

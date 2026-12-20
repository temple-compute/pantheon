# W-90 · OpenFOAM Mesh Convergence

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/openfoam-mesh-convergence-58e97b?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Observed order, extrapolated value and grid convergence index of the Schäfer-Turek cylinder at Re 20, from three or more meshes solved in parallel with OpenFOAM.

![Domain: Engineering](https://img.shields.io/badge/domain-engineering-blue)

## Overview

The workflow runs one built-in case, the steady 2D cylinder-in-a-channel benchmark of Schäfer and Turek (1996) at Re 20, on several meshes. The case is written from scratch for this workflow and solved with `pimpleFoam` from the official ESI OpenFOAM v2606 container (`opencfd/openfoam-run:2606`). Setup scales every block of the blockMesh O-grid with one mesh level, so the meshes are refined systematically; each level is meshed, checked and solved in parallel. The report applies the procedure of Celik et al. (2008) to the three finest levels for drag, lift and pressure difference, and shows the reference interval next to the extrapolated value. The workflow has 3 tasks.

Three things keep known error sources out of the GCI:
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

## Measured results

One run on the defaults (Horus run 3366129c, 24 minutes, 0.11 tokens, one m7i.xlarge):

| Level | Cells | Cd | Cl | dp | dp_cell | Solver time |
|---|---|---|---|---|---|---|
| 16 | 3,672 | 5.57701 | 0.010821 | 0.117313 | 0.116449 | 130 s |
| 24 | 8,196 | 5.57752 | 0.010832 | 0.117348 | 0.116761 | 247 s |
| 36 | 18,540 | 5.57869 | 0.010742 | 0.117393 | 0.116998 | 566 s |
| 36, half step | 18,540 | 5.57867 | 0.010737 | 0.117395 | 0.116999 | 1,048 s |

Every level is inside the Schäfer and Turek intervals for drag and pressure difference (5.57-5.59, 0.1172-0.1176). The level-to-level changes are under 0.05 % and grow with refinement (R 2.26 for Cd, 1.30 for dp), so the report gives no observed order or GCI for them; lift converges oscillatorily with an observed order of 5.2, which the report flags. Halving the time step moved Cd by 3e-6 and dp by 2e-5 (relative), far less than the level differences, so the time step is not the cause. The study shows the solution converged to within 0.05 %, not an asymptotic range.

Without the extrapolation, the wall-cell pressure difference (`dp_cell`) stays below the interval on all three levels; in an earlier run that used it as `dp` (Horus run cd5c4b75) its observed order was 0.8.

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

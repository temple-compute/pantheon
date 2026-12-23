# W-94 · NAMD Run Report

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/namd-run-report-9c34bd?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

One report over all your NAMD runs: energy, temperature, pressure and volume traces, equilibration numbers, ns/day, warnings and errors from the logs, and RMSD, RMSF and radius of gyration from the trajectories.

![Domain: Chemistry](https://img.shields.io/badge/domain-chemistry-blue)

## Overview

Reads the output NAMD already wrote on your cluster; NAMD itself does not run here. Each run folder is read by one map task: its log files are joined in name order as restarts of one simulation on one time axis (plain or gzipped, NAMD 2.x and 3.0.x, CPU, GPU-offload and GPU-resident output). A restart that repeats steps replaces them, minimisation lines stay out of the traces, and logs with different energy columns join on the columns they share. When the folder also holds a topology and DCD files, [MDAnalysis](https://www.mdanalysis.org) 2.11.0 puts the DCD segments end to end in time, removes jumps across the periodic box from the first frame on, fits every frame and reports RMSD, RMSF and radius of gyration. A run that fails is listed with its reason and the others still report. The workflow has 3 tasks.

## Pipeline

```
route    stage every run folder or loose log file, list the rejected ones   ──► staged/, route/route.json
analyse  [map] one run: traces, equilibration numbers, speed, warnings,
         and RMSD, RMSF and Rg when a trajectory is present                 ──► per_run/<run>/
summary  one row per run, plots and dropped runs                            ──► results/summary.csv, results/report.html
```

## Inputs / Outputs

- `runs`: a folder with one subfolder per run. A run holds its NAMD logs (`.log` or `.out`, optionally `.gz`), read in natural name order, and optionally a `.psf` or `.pdb` topology with one or more `.dcd` files. A loose log file at the top level is a run of its own.
- `per_run/<run>/`: `energies.csv` (every ENERGY line with a continuous simulated time in ns), `traces.png`, `result.json` (NAMD version, build, CPU, GPU-offload or GPU-resident mode, GPUs, PEs, time step, whether the last log ended cleanly, the equilibration numbers, ns/day per log file from the `Benchmark time`, `TIMING` and `PERFORMANCE` lines, grouped warnings, errors and exit messages) and, with a trajectory, `trajectory.csv`, `rmsf.csv` and `trajectory.png`.
- `results/summary.csv` and `results/report.html`: one row per run with the plots; rejected and dropped runs with their reason.
- The equilibration numbers are descriptive: over the last part of each run's simulated time (`window`), the mean, standard deviation, linear drift per ns and the shift between the two halves of the window, for temperature, pressure, volume, potential and total energy. They are not a convergence verdict.

## Results on the samples

The samples are a KcsA potassium channel in a POPC bilayer (about 63,000 atoms, CHARMM36m, NAMD 2.14 GPU-offload on 48 PEs and two P100 GPUs): 5 equilibration logs (1.75 ns) and the first 20 production logs (20 ns) with a C-alpha trajectory of one frame per ns. The run took 1 min 23 s on the CPU node for under 0.02 tokens.

- Production, last 10 ns: 309.3 ± 1.2 K, 5 ± 219 bar, volume drift -21 Å³/ns (0.02 standard deviations between the two halves of the window); 62 ns/day from the Benchmark lines and 61 ns/day from TIMING.
- C-alpha RMSD 1.34 Å on average and 1.64 Å at 20 ns, radius of gyration 21.46 ± 0.07 Å. The dataset's own analysis reports a C-alpha RMSD of 1.2 to 1.6 Å over the same span.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `runs` | `examples/runs/` | Folder of NAMD runs |
| `selection` | `protein and name CA` | MDAnalysis selection for RMSD, RMSF and radius of gyration |
| `window` | 0.5 | Fraction of each run's simulated time, counted from its end, for the equilibration numbers |

Each run gets 4 vCPU, 14 GB and a 5-minute walltime on an m7i.xlarge; the samples take 2 to 3 seconds each. For trajectories of millions of frames, raise the map's `walltime` in a copy of the flow.

## Licences

| Part | Licence |
|---|---|
| This workflow | MIT |
| [MDAnalysis](https://github.com/MDAnalysis/mdanalysis) 2.11.0 | LGPL-3.0-or-later |
| [NumPy](https://numpy.org) 2.5.5 | BSD-3-Clause |
| [Matplotlib](https://matplotlib.org) 3.11.2 | Matplotlib licence (PSF-based) |
| Sample runs ([Zenodo 7987081](https://zenodo.org/records/7987081)) | CC0 1.0, see [examples/LICENSE.md](examples/LICENSE.md) |

## References

- NAMD: Phillips et al., [J. Chem. Phys. 2020, 153, 044130](https://doi.org/10.1063/5.0014475); [NAMD 3.0.4 release notes](https://www.ks.uiuc.edu/Research/namd/3.0.4/notes.html) (performance lines and GPU-resident mode)
- MDAnalysis: Michaud-Agrawal et al., [J. Comput. Chem. 2011, 32, 2319](https://doi.org/10.1002/jcc.21787); Gowers et al., [Proc. SciPy 2016](https://doi.org/10.25080/Majora-629e541a-00e)
- Sample data: Bekker, Han and Vorobyov, KcsA in POPC primer, [Zenodo 7987081](https://zenodo.org/records/7987081) (CC0); CHARMM36m: Huang et al., [Nat. Methods 2017, 14, 71](https://doi.org/10.1038/nmeth.4067)

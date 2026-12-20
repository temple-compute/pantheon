# W-76 · LAMMPS EAM Temperature Sweep

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/lammps-eam-temperature-sweep-057b4e?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Melting point, thermal expansion, heat capacity and diffusion of a metal from an EAM potential, every temperature in parallel with LAMMPS.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Give the URL of an `eam/alloy` (setfl) potential, such as one from the NIST Interatomic Potentials Repository, and an element. LAMMPS (stable 22 Jul 2025, update 6, from conda-forge) runs three NPT simulations at every temperature, in parallel: heating from the perfect crystal, cooling from a melt, and a half-crystal, half-liquid coexistence box. The heating and cooling transitions bound the melting point (the hysteresis window); the coexistence box shows on which side of the melting point each temperature lies, so the melting point lands between two neighbouring temperatures. The workflow has 3 tasks.

## Pipeline

```
setup   fetch the potential, read the element's lattice, one point per temperature  ──► potential/, points/, results/setup.json
md      [map] heating, cooling and coexistence NPT per temperature (LAMMPS)          ──► runs/<T>/heating, cooling, coexistence, point.json
report  fits, melting window, coexistence bracket and plots                           ──► results/report.html, summary.csv, sweep.json
```

## Inputs / Outputs

- `potential_url`: an `eam/alloy` file for an fcc or bcc element. The default is the Mishin et al. (2001) Cu potential.
- `results/sweep.json`: the coexistence melting point bracket, the heating and cooling window, the coexistence verdict per temperature, linear fits of the stable crystal up to the low end of the bracket (volumetric and linear thermal expansion, heat capacity), and the volume change on melting at that temperature (undercooled liquid against crystal).
- `results/summary.csv`: per temperature and branch: phase, density, volume and energy per atom, diffusion coefficient, pressure and the height of the g(r) peak.
- `results/report.html`: density, energy, volume and diffusion against temperature for both branches, g(r) curves and the coexistence table.
- `runs/<T>/`: the LAMMPS input, log, time series, g(r) and final data file of each simulation.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `potential_url` | NIST Cu01.eam.alloy | URL of the `eam/alloy` (setfl) file |
| `element` | `Cu` | Element in the file; its lattice and mass come from the file |
| `temperatures` | `300 600 900 1100 1200 1250 1300 1350 1400 1500 1700` | Up to 24 temperatures (K) |
| `cells` | 8 | Cubic cells per side (2048 atoms for fcc); the coexistence box is twice as long along z |
| `melt_K` | 2500 | Melt temperature for the cooling branch and the liquid half of the coexistence box |
| `pressure_bar` | 0 | NPT pressure (bar) |
| `steps_eq` | 10000 | Equilibration steps per temperature (1 fs each) |
| `steps_prod` | 20000 | Averaged production steps per temperature |

Add temperatures around the bracket, or raise `cells` and the step counts, to narrow the melting point.

## References

- [LAMMPS](https://www.lammps.org) and its [documentation](https://docs.lammps.org)
- A. P. Thompson et al., LAMMPS - a flexible simulation tool for particle-based materials modeling at the atomic, meso, and continuum scales, Comput. Phys. Commun. 271, 108171 (2022), [doi:10.1016/j.cpc.2021.108171](https://doi.org/10.1016/j.cpc.2021.108171)
- Y. Mishin et al., Structural stability and lattice defects in copper: Ab initio, tight-binding, and embedded-atom calculations, Phys. Rev. B 63, 224106 (2001), [doi:10.1103/PhysRevB.63.224106](https://doi.org/10.1103/PhysRevB.63.224106)
- [NIST Interatomic Potentials Repository](https://www.ctcms.nist.gov/potentials/)
- J. R. Morris, C. Z. Wang, K. M. Ho and C. T. Chan, Melting line of aluminum from simulations of coexisting phases, Phys. Rev. B 49, 3109 (1994), [doi:10.1103/PhysRevB.49.3109](https://doi.org/10.1103/PhysRevB.49.3109)

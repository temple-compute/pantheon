# W-79 · EIS Circuit Fit Sweep

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/eis-circuit-fit-sweep-0f9dfb?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Kramers-Kronig check, equivalent-circuit fit and Nyquist and Bode figures for every impedance spectrum in a folder.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Loads each file with [Praxis](https://github.com/zmtsikriteas/praxis) (`praxis-sci` 1.0.0; Bio-Logic `.mpr` through [galvani](https://github.com/echemdata/galvani)) and fits every spectrum in parallel with [impedance.py](https://github.com/ECSHackWeek/impedance.py): inductive points dropped, a lin-KK validity test, then a circuit fit (default `R0-p(R1,CPE1)-W1`) with starting values taken from the spectrum and 1/|Z| weighting. A file with several spectra (EC-Lab cycles) gives one fit each. The workflow has 2 tasks.

## Pipeline

```
fit      [map] ignoreBelowX, lin-KK, CustomCircuit fit, Nyquist + Bode per spectrum  ──► per_file/<file>/
summary  one row per spectrum, Nyquist overlay                                       ──► results/eis_fits.csv, results/nyquist.png
```

## Inputs / Outputs

- `spectra`: a folder of impedance files: Bio-Logic `.mpr` (PEIS or GEIS) or `.csv`/`.txt` with frequency, Re(Z) and Im(Z) or −Im(Z) columns. The example holds a potentiostatic and a galvanostatic EC-Lab file, four spectra each.
- `per_file/<file>/<spectrum>.png` and `.svg`: Nyquist with equal axes and Bode, data and fit; `<spectrum>.csv`; `fits.json`.
- `results/eis_fits.csv`: per spectrum the frequency range, lin-KK M, µ and largest residual (% of |Z|), `kk_ok`, reduced χ², each parameter with its standard error.
- `results/nyquist.png`: every spectrum and its fit.

`kk_ok` is false above 1 % residual and empty when lin-KK stopped with fewer than 8 RC elements. Read the parameters of a spectrum that fails lin-KK as suspect.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `spectra` | `examples/spectra/` | Folder of EIS files |
| `circuit` | `R0-p(R1,CPE1)-W1` | Circuit in impedance.py syntax (elements R, C, CPE, W, Wo, Ws, L) |
| `weighting` | `modulus` | `modulus` weights each point by 1/|Z|; `none` uses unit weights |
| `style` | `nature` | Praxis journal style |

## References

- Praxis: [github.com/zmtsikriteas/praxis](https://github.com/zmtsikriteas/praxis) (MIT), `praxis-sci` 1.0.0 on [PyPI](https://pypi.org/project/praxis-sci/1.0.0/)
- impedance.py 1.7.1: [docs](https://impedancepy.readthedocs.io/en/latest/) (MIT); [Murbach et al., JOSS 2020](https://doi.org/10.21105/joss.02349)
- lin-KK: [Schönleber et al., Electrochim. Acta 2014](https://doi.org/10.1016/j.electacta.2014.01.034)
- EIS tutorial: [Lazanas and Prodromidis, ACS Meas. Sci. Au 2023](https://doi.org/10.1021/acsmeasuresciau.2c00070)
- galvani 0.5.0: [github.com/echemdata/galvani](https://github.com/echemdata/galvani) (GPL-3.0, installed at run time)
- Example data (CC BY 4.0): `v1150_PEIS.mpr` and `v1150_GEIS.mpr` from the [galvani test data](https://github.com/echemdata/galvani/tree/master/tests/testdata/v1150) (copyright 2010-2014 Christopher Kerr, CC-BY-4.0 per the repository's `.reuse/dep5`)

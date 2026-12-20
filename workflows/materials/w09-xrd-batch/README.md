# W-77 · XRD Batch

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/xrd-batch-644e96?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Peaks, d-spacings, crystallite sizes and a journal-style figure for every powder XRD scan in a folder.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Runs [Praxis](https://github.com/zmtsikriteas/praxis) (`praxis-sci` 1.0.0) on each scan in parallel: SNIP background, peak search, an [lmfit](https://lmfit.github.io/lmfit-py/) pseudo-Voigt fit per peak, Bragg d-spacing, Scherrer crystallite size and a Williamson-Hall fit, then one table and an overlay of every pattern. Bruker `.brml` and PANalytical `.xrdml` load through fixed readers in `scripts/xrd.py`, because the Praxis 1.0.0 readers fail on real files. FWHM comes from the fit, not from Praxis 1.0.0's raw-curve width, which underestimates it. The wavelength is read from the file when it holds one. The workflow has 2 tasks.

## Pipeline

```
analyse  [map] background, peaks, pseudo-Voigt fits, d, Scherrer, Williamson-Hall, figure  ──► per_scan/<scan>/
summary  one row per scan, stacked overlay                                                   ──► results/xrd_summary.csv, results/overlay.png
```

## Inputs / Outputs

- `scans`: a folder of scans, one per file: `.brml`, `.xrdml`, or two-column `.xy`, `.csv` or `.txt`. The example holds two Bruker scans of bioleaching residues and four PANalytical scans of sands.
- `per_scan/<scan>/peaks.csv`: per peak 2θ, d, height, fitted FWHM, corrected FWHM, Lorentzian fraction, fit R², size and a flag (`fit failed`, `poor fit`, `undersampled`, `resolution-limited`, `above Scherrer range`, `no instrument correction`).
- `per_scan/<scan>/pattern.png` and `.svg`: the scan with its background and sizes; `summary.json`; `curve.csv`.
- `results/xrd_summary.csv`: per scan the wavelength and its source, median Scherrer size, Williamson-Hall size, strain and R².
- `results/overlay.png`: every scan normalised and stacked.

Sizes come only from fits with R² ≥ 0.8, FWHM of at least three steps and a size up to 100 nm. Without an instrument FWHM every size is a lower bound. Kα2 is not stripped, so high-angle Cu Kα peaks split and are flagged.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `scans` | `examples/scans/` | Folder of XRD scans |
| `wavelength` | 0 | Wavelength in Å; 0 reads Kα1 from the file, else Cu Kα1 (1.54056 Å) |
| `instrument_fwhm` | 0 | FWHM (°) of a line-profile standard such as LaB6 on the same optics, subtracted in quadrature; 0 = none |
| `scherrer_k` | 0.9 | Scherrer constant |
| `min_height_pct` | 5 | Minimum peak prominence, % of the largest background-corrected peak |
| `max_peaks` | 12 | Most prominent peaks fitted per scan |
| `style` | `nature` | Praxis journal style: Nature, Science, ACS, Elsevier, Wiley, RSC, Springer, IEEE, MDPI |

## References

- Praxis: [github.com/zmtsikriteas/praxis](https://github.com/zmtsikriteas/praxis) (MIT), `praxis-sci` 1.0.0 on [PyPI](https://pypi.org/project/praxis-sci/1.0.0/)
- lmfit: [lmfit.github.io/lmfit-py](https://lmfit.github.io/lmfit-py/) (BSD-3-Clause)
- Scherrer constant: [Langford and Wilson, J. Appl. Cryst. 1978](https://doi.org/10.1107/S0021889878012844); what Scherrer sizes mean: [Holzwarth and Gibson, Nat. Nanotechnol. 2011](https://doi.org/10.1038/nnano.2011.145)
- Williamson-Hall: [Williamson and Hall, Acta Metall. 1953](https://doi.org/10.1016/0001-6160(53)90006-6)
- Example data (CC BY 4.0): Bruker scans from Klug, [doi:10.5281/zenodo.15658356](https://doi.org/10.5281/zenodo.15658356); PANalytical scans from Radwan, Humphrey and Al-Ramadan, [doi:10.5281/zenodo.4635553](https://doi.org/10.5281/zenodo.4635553)

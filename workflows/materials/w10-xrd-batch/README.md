# W-77 · XRD Batch

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/xrd-batch-644e96?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Peaks, d-spacings, crystallite sizes and a journal-style figure for every powder XRD scan in a folder.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Runs [Praxis](https://github.com/zmtsikriteas/praxis) (`praxis-sci` 1.0.0) on each scan in parallel: background, peak search and an [lmfit](https://lmfit.github.io/lmfit-py/) Kα1/Kα2 pseudo-Voigt doublet fit per peak. It reports Bragg d-spacings, Scherrer crystallite sizes and, when they can be trusted, a Williamson-Hall size and strain. One table and an overlay of every pattern sum up the batch. The workflow has 2 tasks.

## Pipeline

```
analyse  [map] background, peaks, Kα1/Kα2 doublet fits, d, Scherrer, Williamson-Hall, figure  ──► per_scan/<scan>/
summary  one row per scan, stacked overlay                                                   ──► results/xrd_summary.csv, results/overlay.png
```

## Inputs / Outputs

- `scans`: a folder of scans, one per file: `.brml`, `.xrdml`, or two-column `.xy`, `.csv` or `.txt`. The example holds two Bruker scans of bioleaching residues and four PANalytical scans of sands.
- `per_scan/<scan>/peaks.csv`: per peak the Kα1 2θ, d, height, Kα1 FWHM, corrected FWHM, Lorentzian fraction, fit R², size and a flag (`fit failed`, `poor fit`, `undersampled`, `resolution-limited`, `no instrument correction: lower bound`, `Ka2 not modelled`).
- `per_scan/<scan>/pattern.png` and `.svg`: the scan with its background and sizes; `summary.json`; `curve.csv` (measured intensity and the background per point).
- `results/xrd_summary.csv`: per scan the wavelengths and their source, median Scherrer size with a `size_flag`, and the Williamson-Hall size, strain and R² with a `wh_flag` that says why they are empty.
- `results/overlay.png`: every scan normalised and stacked.

Each peak is fitted as a Kα1/Kα2 doublet with one FWHM and shape, the Kα2 line placed from the two wavelengths in the file (Cu Kα2 1.54439 Å when the file has none) at the file's intensity ratio, 0.5 by default; the Kα1 FWHM gives the size. A wavelength input other than Cu Kα1 is fitted as one line and flagged `Ka2 not modelled`. Sizes come only from fits with R² ≥ 0.8, FWHM of at least three steps and, with an instrument FWHM, a peak at least 1.2 × as broad as the instrument's. Without an instrument FWHM every size is a lower bound, and on well-crystallised samples 50-100 nm sizes are often instrument broadening. Williamson-Hall size and strain are reported only with an instrument FWHM, at least three usable peaks, a positive slope and intercept, and a size inside the instrument-limited range; otherwise `wh_flag` names the reason. A `.brml` with several scan ranges or an `.xrdml` with several scans stops with an error: export each one as its own file.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `scans` | `examples/scans/` | Folder of XRD scans |
| `wavelength` | 0 | Kα1 wavelength in Å; 0 reads Kα1 and Kα2 from the file, else Cu Kα1/Kα2 (1.54056/1.54439 Å) |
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

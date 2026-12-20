# W-84 · Vibrational Spectra Batch

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/vibrational-spectra-batch-18d945?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

A CSV, a baseline, a peak table and a figure for every Raman and IR file in a folder, whatever the instrument format.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Reads each file by its first bytes, not its extension: Renishaw `.wdf` with [renishawWiRE](https://github.com/alchem0x2A/py-wdf-reader), Thermo OMNIC `.spa`, Galactic `.spc` and Bruker OPUS with [SpectroChemPy](https://github.com/spectrochempy/spectrochempy), JCAMP-DX with [jcamp](https://github.com/nzhagen/jcamp). The x axis must be in cm⁻¹. Raman or IR comes from the `technique` input or from the file; IR transmittance becomes absorbance, a [pybaselines](https://github.com/derb12/pybaselines) arPLS baseline is subtracted and SciPy finds the peaks. The workflow has 2 tasks.

## Pipeline

```
analyse  [map] sniff format, read, absorbance, arPLS baseline, peaks, figure  ──► per_file/<file>/
summary  one row per file, skipped files with their reason, stacked overlay   ──► results/spectra_summary.csv, results/overlay.png
```

## Inputs / Outputs

- `spectra`: a folder of single spectra. The example holds two Renishaw Raman spectra (calcite ooid at 785 nm, a fluorite fluid inclusion at 514.5 nm), one OMNIC `.spa` and two OPUS IR spectra, an old-format Galactic `.spc` (Nujol) and a JCAMP-DX 4.24 ATR spectrum. The fluorite file is a luminescence case: its strongest sharp lines (910-1394 cm⁻¹ shift) sit at 540-554 nm under 514.5 nm excitation, an emission band, while fluorite's Raman line is the broad feature near 330 cm⁻¹.
- `per_file/<file>/spectrum.csv`: wavenumber, the file's y values, the analysed y, baseline and corrected signal.
- `per_file/<file>/peaks.csv`: position (cm⁻¹, parabola-refined), height, prominence, FWHM in cm⁻¹ and points, and a flag; `spectrum.png` and `.svg`; `summary.json` with the reader, laser wavelength for Raman, units and flags.
- `results/spectra_summary.csv` (format, range, strongest peaks, flags) and `results/overlay.png`.

`.spc` is also the extension of Bruker EPR and EDAX EDS files, so only files whose version byte marks Galactic SPC (new, new big-endian or old format) are read. A WDF map or series, a multi-spectrum SPC or OPUS file, an x axis other than cm⁻¹, a hidden file or one that cannot be read becomes a skipped row with its reason, and the rest of the folder still runs: export one spectrum per file.

With `technique` on `auto`, a `.wdf` is Raman; otherwise "Raman" in the file's data type (JCAMP `DATA TYPE` or `DATATYPE`), title, x-axis title, SPC experiment type or OMNIC experiment; then an absorbance, transmittance or reflectance y unit means IR; then the file name, with a flag. Transmittance is read as %T only when the unit says percent, and %R is left as it is. Absorbance flags (above 2: saturated bands, as in the thick Nujol example; transmittance below 1 %) apply to IR only; flags for peaks narrower than 2 points (cosmic rays) and bands broader than 200 cm⁻¹ (a real broad band or fluorescence residue) to Raman only. Peaks within 50 cm⁻¹ of either end and units missing from the file are flagged for both.

On the examples (run on Horus): calcite bands at 1087, 712, 282 and 157 cm⁻¹, quartz at 1083, 797/779 and 460 cm⁻¹, and the Nujol `.spc` flagged for absorbance above 2.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `spectra` | `examples/spectra/` | Folder of spectra |
| `technique` | `auto` | `auto` (from the file), `raman` or `ir` |
| `baseline_lam` | 1000000 | arPLS smoothness (`lam`, second differences, at most 50 iterations, tolerance 1e-3); 0 = no baseline |
| `min_prominence_pct` | 5 | Minimum peak prominence, % of the corrected maximum |
| `max_peaks` | 20 | Most prominent peaks kept per spectrum |
| `style` | `nature` | Praxis journal style: Nature, Science, ACS, Elsevier, Wiley, RSC, Springer, IEEE, MDPI |

## References

- Readers: renishawWiRE 0.1.16 (MIT), SpectroChemPy 1.4.0 (CeCILL-B), jcamp 1.3.2 (MIT)
- Baselines: pybaselines 1.2.1 (BSD-3-Clause), arPLS: [Baek et al., Analyst 2015](https://doi.org/10.1039/C4AN01061B)
- Praxis (journal styles): [github.com/zmtsikriteas/praxis](https://github.com/zmtsikriteas/praxis) (MIT)
- Example data, renamed without spaces, otherwise unmodified originals with their headers as published:
  - CC0: `Ooid.wdf` from Toniolo, [doi:10.5061/dryad.ns1rn8q00](https://doi.org/10.5061/dryad.ns1rn8q00); `FTIR_PAA.SPA` from Alberts et al., [doi:10.5061/dryad.3bk3j9kmn](https://doi.org/10.5061/dryad.3bk3j9kmn)
  - CC BY 4.0: `Fluorite_inclusion_vapour.wdf` from Liu, [doi:10.5281/zenodo.13353392](https://doi.org/10.5281/zenodo.13353392); `NUJOL1.SPC` from Ivanova, [doi:10.5281/zenodo.2248038](https://doi.org/10.5281/zenodo.2248038); `Pure_quartz_sandstone_fine_powder_abs_1.0` from Rost and Green, [doi:10.5281/zenodo.6327619](https://doi.org/10.5281/zenodo.6327619); `FTIR_gC3N4.0` from Sk, [doi:10.5281/zenodo.14013480](https://doi.org/10.5281/zenodo.14013480); `ATR-IR_Comp_1.dx` from Jaster, Dressler, Geitner and Groß, [doi:10.5281/zenodo.7849381](https://doi.org/10.5281/zenodo.7849381)

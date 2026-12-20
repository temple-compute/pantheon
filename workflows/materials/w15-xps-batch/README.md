# W-83 · XPS Batch

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/xps-batch-b8a684?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Binding-energy calibration, background-subtracted areas, atomic % and a figure for every region of every XPS file in a folder.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Reads each VAMAS (`.vms`) file with [vamas](https://github.com/matkrin/vamas) and analyses every file in parallel and every block in it: kinetic energy becomes binding energy, counts become counts per second (unless the file already stores `c/s`), the energy scale gets the calibration you choose, and each region gets an iterated Shirley (or straight-line) background, its area and the position and FWHM of its largest peak. Atomic % comes from the sensitivity factors (RSFs) you give or the ones the file's CasaXPS regions carry; without them you get areas. A hidden file, a file that is not `.vms` or one that cannot be read becomes a skipped row with its reason, and the rest of the folder still runs. The workflow has 2 tasks.

## Pipeline

```
analyse  [map] BE scale, calibration, background, area, main peak, atomic %, figure per region  ──► per_file/<file>/
summary  one row per region of every file, stacked surveys                                     ──► results/xps_regions.csv, results/surveys.png
```

## Inputs / Outputs

- `spectra`: a folder of `.vms` files, one sample each. The example holds a BAM reference measurement of Al-coated TiO2 nanoparticles (13 blocks, no RSFs) and two TiO2 membrane and Ti foil measurements whose CasaXPS regions carry RSFs.
- `per_file/<file>/regions.csv`: per block the pass energy, scans, shift applied, background, window (`CasaXPS region in the file` or `whole block`), area (counts/s·eV), transmission-corrected area, mean transmission, main peak BE and FWHM, RSF and its source, the file's own CasaXPS component areas and flags.
- `per_file/<file>/atomic_percent.csv` (when RSFs exist): atomic % from the regions and the same windows on the survey; `<block>.png` and `.csv` per block; `summary.json` with the calibration note.
- `results/xps_regions.csv` (skipped files listed with their reason) and `results/surveys.png`.

The stored energy axis of a VAMAS file is never calibrated: CasaXPS keeps its calibration as a `Calib M = <measured> A = <actual> BE ADD` line in each block comment, and its region limits in the calibrated frame. `file` applies that line, `c1s` puts the maximum of the whole C 1s envelope at `c1s_be` (not the C–C component when oxidised carbon dominates), `none` keeps the measured scale; every file says which was used and flags shifts above 2 eV (charging). Adventitious C 1s referencing is arbitrary, so read shifts of a few tenths of an eV between samples with care. Atomic % is (area / RSF) normalised over the listed regions. When the blocks carry a Transmission variable, the areas are transmission-corrected (net counts divided by the transmission channel by channel), the convention of the RSFs CasaXPS stores; without one the summary says the areas are uncorrected. No escape-depth correction. No RSF library ships with the flow, because the vendor sets are not openly licensed and RSFs depend on the instrument. Region flags mark peaks at the window edge, spikes, missing peaks, a Shirley background that could not converge (then a straight line is used) and areas more than 15 % off the file's own CasaXPS components.

On the examples (run on Horus): Ti 2p3/2 at 458.2-459.2 eV; the TiO2 membrane gives O 33.2, C 54.2, Ti 11.5 and Ca 1.2 at.%, where the author's CasaXPS components stored in the file give O 34.7, C 54.0 and Ti 11.3.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `spectra` | `examples/spectra/` | Folder of VAMAS files |
| `background` | `shirley` | `shirley` (iterated, end points averaged over 3 channels) or `linear` (straight line between the end points) |
| `calibration` | `file` | `file`, `c1s` or `none` (see above) |
| `c1s_be` | 284.8 | C 1s reference in eV for `c1s` |
| `rsf` | `none` | Your RSFs as `C1s=0.278;O1s=0.78`; `none` uses the file's CasaXPS RSFs, else areas only |
| `style` | `nature` | Praxis journal style: Nature, Science, ACS, Elsevier, Wiley, RSC, Springer, IEEE, MDPI |

## References

- vamas 0.2.0: [github.com/matkrin/vamas](https://github.com/matkrin/vamas) (BSD-3-Clause); the VAMAS format: [Dench, Hazell and Seah, Surf. Interface Anal. 1988](https://doi.org/10.1002/sia.740130202)
- Backgrounds: [Engelhard et al., J. Vac. Sci. Technol. A 2020](https://doi.org/10.1116/6.0000359); curve fitting: [Major et al., J. Vac. Sci. Technol. A 2020](https://doi.org/10.1116/6.0000377)
- C 1s referencing: [Greczynski and Hultman, Prog. Mater. Sci. 2020](https://doi.org/10.1016/j.pmatsci.2019.100591)
- Praxis (journal styles): [github.com/zmtsikriteas/praxis](https://github.com/zmtsikriteas/praxis) (MIT)
- Example data (CC BY 4.0, unmodified originals with their headers as published): `jrc620001-xps.vms` from Radnik, BAM reference data, [doi:10.5281/zenodo.4986068](https://doi.org/10.5281/zenodo.4986068); `ti-memb-19-02-25-t.vms` and `ti-foil-25-02-25-t-mm.vms` from Iatsunskyi, [doi:10.5281/zenodo.20022469](https://doi.org/10.5281/zenodo.20022469)

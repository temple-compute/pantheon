# W-85 · Thermal Analysis Batch

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/thermal-analysis-batch-7116d5?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

DSC onsets, peaks, enthalpies and Tg, and TGA mass-loss steps for every thermal run in a folder.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Reads NETZSCH `.ngb-*` files with [pyngb](https://github.com/GraysonBellamy/pyngb) and NETZSCH, TA Instruments TRIOS and units-row text exports with pandas, splits every run into heating and cooling segments from dT/dt, and analyses each file in parallel: DSC peaks with extrapolated onsets and enthalpies, the glass transition, and TGA steps from the derivative. The workflow has 2 tasks.

## Pipeline

```
analyse  [map] read, segments, DSC events per segment, TGA steps, figure  ──► per_file/<file>/
summary  one row per event of every file, event map                       ──► results/thermal_events.csv, results/events.png
```

## Inputs / Outputs

- `runs`: a folder of runs, one per file. The example holds NETZSCH DSC 204 F1 exports of PEF and PBF (second heating), a NETZSCH TGA export of PBF, a TA Instruments TRIOS export of a NiTi shape-memory wire (10 procedure segments side by side) and a DSC text export with decimal commas (instrument not named in the file).
- `per_file/<file>/dsc_events.csv`: per segment (heating or cooling, rate) each event with its type, extrapolated onset, peak or midpoint Tg, limits, ΔH in J/g and notes; `tga.csv` (T, mass %, DTG); `thermal.png` and `.svg`; `summary.json` with the reader, decimal mark, sign convention and flags.
- `results/thermal_events.csv` and `results/events.png`.

Methods. Segments: |dT/dt| above 0.5 K/min over at least 20 K; peaks in the first 10 K of a ramp are the start-up hook and are skipped. DSC peaks: prominence above `min_prominence_pct` of the segment's range; limits where the slope falls below 10 % of the steepest flank, at most 3 half widths out (`limit capped` notes a broader event, whose ΔH is then a lower bound); a straight baseline between them; onset = tangent at the steepest leading-edge point crossed with that baseline; ΔH = time integral of heat flow minus baseline. Tg (heating): midpoint between tangents 10 K before and after the step; an endotherm after which the signal stays shifted is reported as Tg with its enthalpy-relaxation peak, not as a melting peak. TGA: DTG from a 5 K Savitzky-Golay filter, steps between DTG minima, onset = tangent at the DTG peak crossed with the starting mass, T at 5 % loss and residue. Heat flow in W/g or mW/mg gives ΔH; µV (raw NGB) gives temperatures only. The exotherm direction comes from the file (`#EXO`) or the input, else exo up is assumed and flagged. STA runs get no Tg search. NGB mass and DSC are raw: no correction file and no buoyancy correction.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `runs` | `examples/runs/` | Folder of thermal runs |
| `exo` | `auto` | Exotherm direction: `auto` (from the file, else up), `up`, `down` |
| `min_prominence_pct` | 10 | Minimum DSC peak, % of the segment's signal range |
| `min_loss_pct` | 1 | Smallest TGA step reported, % mass |
| `style` | `nature` | Praxis journal style: Nature, Science, ACS, Elsevier, Wiley, RSC, Springer, IEEE, MDPI |

## References

- pyngb 0.6.1: [github.com/GraysonBellamy/pyngb](https://github.com/GraysonBellamy/pyngb) (MIT)
- Praxis (journal styles): [github.com/zmtsikriteas/praxis](https://github.com/zmtsikriteas/praxis) (MIT)
- Example data (CC BY 4.0), renamed without spaces: `ExpDat_*` and `TGA_PBF-m_10Kmin-nitrogen.txt` from Paszkiewicz et al., [doi:10.5281/zenodo.18923448](https://doi.org/10.5281/zenodo.18923448); `dsc_sma_niti_memry_asreceived.csv` from Hannequart, Benzarti, Caron and Peigney, [doi:10.5281/zenodo.2393624](https://doi.org/10.5281/zenodo.2393624) (instrument network address removed); `FTPO_300124_DSC_Sample_1_V01.txt` from Lorber et al., [doi:10.5281/zenodo.11386254](https://doi.org/10.5281/zenodo.11386254)

# W-85 · Thermal Analysis Batch

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/thermal-analysis-batch-7116d5?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

DSC onsets, peaks, enthalpies and Tg, and TGA mass-loss steps for every thermal run in a folder.

![Domain: Materials](https://img.shields.io/badge/domain-materials-blue)

## Overview

Reads NETZSCH STA `.ngb-ss3`, `.ngb-bs3` and `.ngb-ds3` files with [pyngb](https://github.com/GraysonBellamy/pyngb) and NETZSCH, TA Instruments TRIOS and units-row text exports with pandas, splits every run into heating and cooling segments from dT/dt, and analyses each file in parallel: DSC peaks with extrapolated onsets and enthalpies, the glass transition, and TGA steps from the derivative. A hidden file or one that cannot be read becomes a skipped row with its reason, and the rest of the folder still runs. The workflow has 2 tasks.

## Pipeline

```
analyse  [map] read, segments, DSC events per segment, TGA steps, figure  ──► per_file/<file>/
summary  one row per event of every file, skipped files, event map        ──► results/thermal_events.csv, results/events.png
```

## Inputs / Outputs

- `runs`: a folder of runs, one per file. The example holds NETZSCH DSC 204 F1 exports of PEF and PBF (second heating), a NETZSCH TGA export of PBF, a TA Instruments TRIOS export of a NiTi shape-memory wire (10 procedure segments side by side) and a DSC text export with decimal commas (instrument not named in the file).
- `per_file/<file>/dsc_events.csv`: per segment (heating or cooling, rate) each event with its type, extrapolated onset, peak or midpoint Tg, limits, ΔH in J/g and notes; `tga.csv` (T, mass %, DTG); `thermal.png` and `.svg`; `summary.json` with the reader, decimal mark, sign convention and flags.
- `results/thermal_events.csv` and `results/events.png`.

Methods. Segments: |dT/dt| above 0.5 K/min over at least 20 K; peaks in the first 10 K of a ramp are the start-up hook and are skipped. DSC candidates: prominence above `min_prominence_pct` of the segment's range on a lightly smoothed copy (Savitzky-Golay over 0.5 K, at least 5 points; the window is in each event's output). A smoothing window of several kelvin would flatten a 1 K wide melt and add false exotherms beside it, so peak temperature, baseline ends and ΔH come from the raw signal. Two filters drop candidates: the flat stretch between two events of the other sign, and an overshoot next to an opposite peak at least twice as prominent. Limits: walk out until the slope falls below 7 % of the steepest flank, then one half width further before the peak and as far again after it (the thermal-lag tail); never past the flattest point between the peak and a neighbouring one (noted as a split, ΔH approximate) nor 8 half widths out (`limit capped`: a broader event, ΔH a lower bound). A straight baseline between the limits; onset = tangent at the steepest leading-edge point crossed with that baseline; ΔH = time integral of heat flow minus baseline. The self-test checks a 1 K wide melt and an indium-like melt (1 K rise, 0.6 K tail): onset within 0.2 K, ΔH within 5 %, no false exotherm. Tg (heating): midpoint between tangents 10 K before and after the step; an endotherm after which the signal stays shifted is reported as Tg with its enthalpy-relaxation peak, not as a melting peak. TGA: DTG from a 5 K Savitzky-Golay filter, steps between DTG minima, onset = tangent at the DTG peak crossed with the starting mass; total loss, T at 5 % loss and residue against the run's first point, with any loss before the heating ramp flagged. Heat flow in W/g or mW/mg gives ΔH; µV (raw NGB) gives temperatures only. The exotherm direction comes from the file (`#EXO`) or the input, else exo up is assumed and flagged. STA runs get no Tg search. NGB mass and DSC are raw: no correction file and no buoyancy correction.

On the examples (run on Horus): PBF Tg 36.1 °C, cold crystallisation 110.8 °C (38.4 J/g) and melting 168.8 °C (34.4 J/g), where the authors report 36.2 °C, 111.4 °C (39.74 J/g) and 169 °C (33.75 J/g) ([Paszkiewicz et al., Materials 2025](https://doi.org/10.3390/ma18174040)); near-equal cold-crystallisation and melting enthalpies mean the sample was amorphous before the scan. PEF Tg 86.4 °C with no melting; PBF TGA one step at 382 °C (DTG peak), 93.8 % loss, T5% 351 °C.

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
- Example data (CC BY 4.0), renamed without spaces, otherwise unmodified originals with their headers as published: `ExpDat_*` and `TGA_PBF-m_10Kmin-nitrogen.txt` from Paszkiewicz et al., [doi:10.5281/zenodo.18923448](https://doi.org/10.5281/zenodo.18923448); `dsc_sma_niti_memry_asreceived.csv` from Hannequart, Benzarti, Caron and Peigney, [doi:10.5281/zenodo.2393624](https://doi.org/10.5281/zenodo.2393624) (instrument network address removed); `FTPO_300124_DSC_Sample_1_V01.txt` from Lorber et al., [doi:10.5281/zenodo.11386254](https://doi.org/10.5281/zenodo.11386254)

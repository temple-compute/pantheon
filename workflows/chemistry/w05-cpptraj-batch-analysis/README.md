# W-93 · cpptraj Batch Trajectory Analysis

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/cpptraj-batch-trajectory-analysis-cd313c?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

RMSD, RMSF, radius of gyration, hydrogen bonds and clusters for a whole folder of MD trajectories with cpptraj from AmberTools 26, one system per map task.

![Domain: Chemistry](https://img.shields.io/badge/domain-chemistry-blue)

## Overview

Runs the standard first-pass analysis of an MD run with [cpptraj](https://github.com/Amber-MD/cpptraj) (AmberTools 26 from conda-forge) on every system in a folder, in parallel: imaging, solvent removal, fitted RMSD, mass-weighted radius of gyration, RMSF per residue after a fit to the average structure, solute hydrogen bonds and hierarchical clustering with a representative structure per cluster. Any topology and trajectory format cpptraj reads works, so Amber NetCDF, DCD, XTC and TRR output all fit. A system cpptraj cannot read, or whose mask or reference does not fit, is listed with the reason before any analysis, and one that fails during analysis is dropped from the map and listed in the report, so one bad system never stops the others.

## Pipeline

```
route     check each system folder: topology, trajectories, frames, mask, reference      ──► staged/, route/route.json
analyze   [map] cpptraj per system: autoimage, strip, RMSD, Rg, RMSF, H-bonds, clusters ──► per_system/<name>/
summary   one row per system, rejected and failed systems with their reason             ──► results/summary.csv, results/report.html
```

## Inputs / Outputs

- `trajectories`: one folder per system with exactly one Amber topology (`.prmtop` or `.parm7`) and one or more trajectories (`.nc`, `.ncdf`, `.mdcrd`, `.crd`, `.x`, `.dcd`, `.xtc`, `.trr`). Every trajectory in the folder is read and joined in natural name order (`prod2` before `prod10`), so keep equilibration files out. Optional: a reference structure named `ref.rst7`, `ref.ncrst`, `ref.inpcrd` or `ref.pdb` (RMSD is then measured to it instead of the first frame) holding either every atom of the topology or only the solute atoms, in topology order and with whole molecules, and a `settings.json` with `mask`, `stride`, `cluster_epsilon` or `reference` for that system only.
- `per_system/<name>/`: `result.json` with the numbers below, the cpptraj input and log, the `.dat` time series (RMSD, radius of gyration, hydrogen-bond count, RMSF per residue, cluster per frame), `hbond_avg.dat` with every solute hydrogen bond and its occupancy, `cluster_summary.dat`, one PDB per cluster representative and `analysis.png`.
- `results/summary.csv` and `results/report.html`: one row per system with frames analysed, mean, last and maximum RMSD, mean and spread of the radius of gyration, mean hydrogen bonds, number of clusters and the largest cluster's share, the most flexible residue, and the reason for every rejected or failed system; the report embeds each system's figure.

How each value is computed:

- **Solute**: everything except water and monatomic ions. These are stripped after imaging, and cpptraj renumbers the residues that are left from 1, so every mask, including a `mask` you set, counts solute residues only: a residue after an ion or a kept water has a lower number than in the topology.
- **Fit atoms**: `mask` = `auto` picks protein C-alpha atoms, else nucleic-acid C4' atoms, else solute heavy atoms. A mask that selects no solute atom is rejected before any analysis.
- **Imaging**: `autoimage` whenever the topology or the trajectory has a box, before anything else.
- **RMSD**: best fit on the fit atoms, to the first frame or the reference.
- **Radius of gyration**: heavy atoms of the protein and nucleic-acid residues (the whole solute when there are none, so lipids and cofactors do not dominate it), mass-weighted.
- **RMSF**: per residue (mass-weighted), after fitting every frame to the average structure.
- **Hydrogen bonds**: within the protein and nucleic-acid residues (the whole solute when there are none), cpptraj defaults (3.0 Å heavy-atom distance, 135° angle).
- **Stride**: applies within each trajectory file, from its first frame; plots use the frame index after the stride.
- **Clusters**: hierarchical, average linkage, best-fit RMSD on the fit atoms, stopped at `cluster_epsilon`; above 2,000 frames a sieve keeps it to about 2,000.

## Results on the samples

- With the defaults, the six sample folders ran in 1 min 58 s from launch to report, for 0.01 tokens. Each map task took 1-2 s; the rest is the node and the AmberTools environment.
- Trp-cage (GBn2, 80 frames over 320 ps): the C-alpha RMSD moves from about 1.2 Å to about 2.1 Å at frame 33 and stays there, and clustering at 1.5 Å splits the run into 3 clusters (60%, 39% and 1% of frames). The termini are the most flexible residues (Asn1 2.70 Å, Ser20 2.12 Å).
- Tryptophan zipper 2 (GBn2, 140 frames over 560 ps) stays within 1.06 Å of its first frame, in one cluster, with 4.1 hydrogen bonds on average.
- Chignolin in OPC water (3,924 atoms, 40 frames over 200 ps) is imaged and stripped to its 138 solute atoms; RMSD stays under 1.31 Å, in one cluster.
- `two-chains` (Trp-cage, one Na+, then the tryptophan zipper) fits on all 32 C-alpha atoms and labels the zipper residues 21-32, the numbers left once the ion is stripped. Its chains move independently, so its RMSD and cluster count are large by construction.
- `mismatch` and `wrong-mask` are rejected before any analysis, with "Number of atoms in NetCDF file (304) does not match number in associated topology (218)!" and "mask :40-50@CA selects no atoms; residue numbers count solute residues only (1-12), without water and ions". The other systems finish normally.
- At scale, 1,000 frames of a 104,368-atom periodic system (in 10 files) took 7.4 s in the analysis task, cpptraj reading 768 frames per second, and 4.7 s in the check.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `trajectories` | `examples/trajectories/` | Folder of system folders |
| `mask` | `auto` | Amber mask for the fit, RMSD, RMSF and clustering, with residues counted over the solute only, e.g. `@CA` or `:1-120@CA,C,N` |
| `stride` | 1 | Analyse every Nth frame |
| `cluster_epsilon` | 1.5 | Cluster cut-off in Å of RMSD on the fit atoms |

Each system runs as one map task with 2 vCPU, 7 GB and a 10-minute walltime, two at a time on one m7i.xlarge (4 vCPU, 16 GiB); the check has 20 minutes for the whole folder. A system that runs out of time is dropped and listed as failed. The conda-forge cpptraj is single-threaded, so the map spreads systems, not frames, over the cores. For long trajectories, set `stride` so each system keeps a few thousand frames, or raise the map's `walltime` in a copy of the flow.

## Licences

- [AmberTools 26](https://ambermd.org/AmberTools.php) from [conda-forge](https://anaconda.org/conda-forge/ambertools): GPL-3.0-or-later, LGPL-3.0-or-later, BSD-3-Clause and MIT parts; [cpptraj](https://github.com/Amber-MD/cpptraj) is GPL-3.0-or-later and [ParmEd](https://github.com/ParmEd/ParmEd), which reads the topology, is LGPL. [Matplotlib](https://matplotlib.org/) draws the figures under its PSF-based Matplotlib License.
- The example trajectories were generated for this workflow with AmberTools 26 and [OpenMM](https://openmm.org/) 8.6 (MIT, with LGPL parts) from the CC0 PDB entries 1L2Y, 1LE1 and 1UAO, and are released as CC0; see `examples/LICENSE.md`.

## References

- cpptraj: Roe, Cheatham, [J. Chem. Theory Comput. 2013, 9, 3084](https://doi.org/10.1021/ct400341p); [Amber 2026 Reference Manual](https://ambermd.org/doc12/Amber26.pdf), chapter 38
- ff19SB: Tian et al., [J. Chem. Theory Comput. 2020, 16, 528](https://doi.org/10.1021/acs.jctc.9b00591); OPC: Izadi, Anandakrishnan, Onufriev, [J. Phys. Chem. Lett. 2014, 5, 3863](https://doi.org/10.1021/jz501780a)
- Example structures: [1L2Y](https://www.rcsb.org/structure/1L2Y), [1LE1](https://www.rcsb.org/structure/1LE1), [1UAO](https://www.rcsb.org/structure/1UAO)

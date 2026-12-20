# Materials: force-field and characterization workflows

Workflows 01-08 are native Horus ports of the [atomate2](https://github.com/materialsproject/atomate2) force-field flows from the Materials Project: they run with machine-learned interatomic potentials (MACE-MP-0 by default) and fan the expensive steps out as parallel tasks. Workflow 09 runs a LAMMPS EAM temperature sweep. Workflows 10-12 analyse measured instrument data (XRD, battery cycling, impedance) with [Praxis](https://github.com/zmtsikriteas/praxis), and workflows 15-17 read XPS, Raman and IR, and DSC and TGA instrument files directly, one parallel task per file. Workflows 13-14 run plane-wave DFT with [Quantum ESPRESSO](https://www.quantum-espresso.org) and SSSP pseudopotentials: cutoff and k-point convergence, and equations of state.

## Workflows

| # | Directory | Workflow | Upstream |
|---|---|---|---|
| 01 | [w01-mlff-eos](w01-mlff-eos/) | Equation of State | [atomate2 `ForceFieldEosMaker`](https://github.com/materialsproject/atomate2) (BSD) |
| 02 | [w02-mlff-elastic](w02-mlff-elastic/) | Elastic Tensor | [atomate2 `ElasticMaker`](https://github.com/materialsproject/atomate2) (BSD) |
| 03 | [w03-mlff-phonons](w03-mlff-phonons/) | Phonons | [atomate2 `PhononMaker`](https://github.com/materialsproject/atomate2) (BSD) |
| 04 | [w04-mlff-gruneisen](w04-mlff-gruneisen/) | Grüneisen Parameters | [atomate2 `GruneisenMaker`](https://github.com/materialsproject/atomate2) (BSD) |
| 05 | [w05-mlff-qha](w05-mlff-qha/) | Quasi-Harmonic Approximation | [atomate2 `ForceFieldQhaMaker`](https://github.com/materialsproject/atomate2) (BSD) |
| 06 | [w06-mlff-mpmorph](w06-mlff-mpmorph/) | MPMorph Amorphous Structures | [atomate2 `MPMorphMLFFMDMaker`](https://github.com/materialsproject/atomate2) (BSD) |
| 07 | [w07-mlff-approxneb](w07-mlff-approxneb/) | ApproxNEB Ion Migration | [atomate2 `ForceFieldApproxNebFromEndpointsMaker`](https://github.com/materialsproject/atomate2) (BSD) |
| 08 | [w08-mlff-relax-screen](w08-mlff-relax-screen/) | Relax and Stability Screen | [atomate2 force-field jobs](https://github.com/materialsproject/atomate2) (BSD) |
| 09 | [w09-lammps-eam-temperature-sweep](w09-lammps-eam-temperature-sweep/) | LAMMPS EAM Temperature Sweep | [LAMMPS](https://www.lammps.org) (GPL-2.0) |
| 10 | [w10-xrd-batch](w10-xrd-batch/) | XRD Batch | [Praxis](https://github.com/zmtsikriteas/praxis) `analyse_xrd` building blocks (MIT) |
| 11 | [w11-battery-cycling-batch](w11-battery-cycling-batch/) | Battery Cycling Batch | [Praxis](https://github.com/zmtsikriteas/praxis) `battery_cycling` (MIT) |
| 12 | [w12-eis-circuit-fit-sweep](w12-eis-circuit-fit-sweep/) | EIS Circuit Fit Sweep | [impedance.py](https://github.com/ECSHackWeek/impedance.py) (MIT) |
| 13 | [w13-qe-convergence-sweep](w13-qe-convergence-sweep/) | QE Convergence Sweep | [Quantum ESPRESSO](https://www.quantum-espresso.org) (GPL-2.0) with [SSSP](https://archive.materialscloud.org/record/2023.65) (CC BY 4.0) |
| 14 | [w14-qe-equation-of-state](w14-qe-equation-of-state/) | QE Equation of State | [Quantum ESPRESSO](https://www.quantum-espresso.org) (GPL-2.0) with [SSSP](https://archive.materialscloud.org/record/2023.65) (CC BY 4.0) |
| 15 | [w15-xps-batch](w15-xps-batch/) | XPS Batch | [vamas](https://github.com/matkrin/vamas) (BSD-3-Clause) |
| 16 | [w16-vibrational-spectra-batch](w16-vibrational-spectra-batch/) | Vibrational Spectra Batch | [SpectroChemPy](https://github.com/spectrochempy/spectrochempy) (CeCILL-B), [pybaselines](https://github.com/derb12/pybaselines) (BSD-3-Clause) |
| 17 | [w17-thermal-analysis-batch](w17-thermal-analysis-batch/) | Thermal Analysis Batch | [pyngb](https://github.com/GraysonBellamy/pyngb) (MIT) |

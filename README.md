# Horus Workflow Repository

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Release](https://img.shields.io/github/v/release/temple-compute/pantheon)](https://github.com/temple-compute/pantheon/releases)
[![Stars](https://img.shields.io/github/stars/temple-compute/pantheon?style=social)](https://github.com/temple-compute/pantheon/stargazers)
[![Horus Runtime](https://img.shields.io/badge/runtime-horus--runtime-4B32C3)](https://github.com/temple-compute/horus-runtime)

> Production-ready workflows for the **Horus Runtime**: materials properties, CFD, LLM training and fine-tuning, molecular dynamics, virtual screening, nf-core pipelines and more. Each workflow is a multi-stage pipeline that routes every stage to the right cluster type automatically: HPC, cloud, or local.

**Why Pantheon?** Stop writing glue code. Declare your pipeline once and Horus runs it across heterogeneous compute, streams logs live, retries failures, and produces typed artifacts you can trace.

**Star the repo** ⭐ if you build scientific pipelines, it helps more people find these workflows.

Each workflow directory contains:
- `README.md`: purpose, pipeline, inputs/outputs, and parameters
- `workflow.yaml` or `run.py`: a plain Horus workflow definition or Python workflow builder
- `scripts/`: small stage scripts and helper code when needed

## Getting Started

```bash
# 1. Install uv (recommended)
curl -LsSf https://astral.sh/uv/install.sh | sh

# 2. Clone this repo
git clone https://github.com/temple-compute/pantheon
cd pantheon

# 3. Install horus-runtime from inside any workflow directory
cd workflows/bioinformatics/w01-flu-segments-starter
uv sync
# or, if you prefer pip:
# pip install 'horus-runtime[all]'

# 4. Run the workflow: about 10 seconds on a laptop, no GPU
uv run horus run workflow.yaml

# 5. Open the report (on Linux, xdg-open)
open horus_workflow_results/results/report.html
```

This one checks a small set of influenza sequences, translates them to proteins and builds an HTML report. The first run downloads about 50 MB.

Many other workflows have a `terraform` target, which needs Temple Compute OS. To run one of them on your machine, set each `terraform` target in its `workflow.yaml` to `{kind: local}`.

> **BioExcel workflows** also require a conda-family tool (`micromamba`, `mamba`, or `conda`) on your `PATH`. Their executors build conda environments to provision GROMACS, AMBER, and related simulation tools. More on executors at [docs.templecompute.com](https://docs.templecompute.com/guides/concepts).

## Workflows

### Drug Discovery

| ID | Workflow | Description |
|---|---|---|
| W-01 | [Boltz-2 Virtual Screening](workflows/drug-discovery/w01-boltz2-virtual-screening/README.md) | Screen a SMILES library against a protein sequence with Boltz-2 co-folding and affinity, ranked shortlist |
| W-02 | [AutoDock Vina Docking](workflows/drug-discovery/w02-autodock-vina-docking/README.md) | Dock a ligand library into an uploaded or RCSB-fetched receptor with AutoDock Vina: prep → dock → rank |
| W-32 | [DrugFlow + Boltz-2 Affinity](workflows/drug-discovery/w03-drugflow-boltz-affinity/README.md) | Generate pocket-conditioned molecules with DrugFlow, then score each one for binding affinity (ΔG) with Boltz-2 |
| W-33 | [Lacuna Cryptic Pocket Discovery](workflows/drug-discovery/w06-lacuna-cryptic-pocket-discovery/README.md) | Find cryptic binding pockets in an uploaded or RCSB-fetched structure across a conformational ensemble with Lacuna |
| W-34 | [Lacuna + AutoDock Vina Docking](workflows/drug-discovery/w07-lacuna-vina-docking/README.md) | Lacuna cryptic pocket discovery, then box a selected pocket and dock a ligand library with AutoDock Vina |
| W-35 | [cMD Replicas (AMBER)](workflows/drug-discovery/w04-cmd/README.md) | PDB ID to report with AMBER: protonate (PROPKA), parameterize ligands (GAFF2), solvate, equilibrate and run production MD across N parallel replicas, then analyze and cluster |
| W-36 | [OpenDDE Co-folding Screen](workflows/drug-discovery/w08-opendde-cofolding-screen/README.md) | Co-fold a protein–ligand library with OpenDDE (optional MSA toggle) and rank complexes by interface confidence |
| W-37 | [OpenFE RBFE (TYK2)](workflows/drug-discovery/w09-openfe-rbfe-tyk2/README.md) | Charge ligands, plan an RBFE network, run one OpenFE quickrun per leg as a map, gather ΔΔG |
| W-38 | [OpenADMET CYP3A4 Models](workflows/drug-discovery/w10-openadmet-cyp3a4/README.md) | Train one OpenADMET anvil model per architecture in parallel, compare them statistically, predict with the best |
| W-39 | [OpenFF Protein-Ligand MD](workflows/drug-discovery/w11-openff-protein-ligand-md/README.md) | Solvate, parameterize with OpenFF Sage + ff14SB via Interchange, run OpenMM replicas in parallel, analyze |

### BioExcel Building Blocks

| ID | Workflow | Description |
|---|---|---|
| W-03 | [GROMACS Protein MD Setup](workflows/bioexcel_building_blocks/w01-gromacs-md-setup/README.md) | Full MD setup for lysozyme 1AKI using GROMACS: topology → solvation → equilibration → production MD |
| W-04 | [Ligand Parameterization (GAFF / ACPype)](workflows/bioexcel_building_blocks/w02-ligand-parameterization/README.md) | Generate GROMACS force-field parameters for a small-molecule ligand via OpenBabel and ACPype/GAFF |
| W-05 | [AMBER Protein MD Setup](workflows/bioexcel_building_blocks/w03-amber-md-setup/README.md) | Full MD setup for lysozyme 1AKI using AMBER: LEaP topology → solvation → equilibration → production MD + analysis |
| W-09 | [GROMACS Protein-Ligand Complex MD Setup](workflows/bioexcel_building_blocks/w04-gromacs-protein-ligand-complex-md-setup/README.md) | Full MD setup for a T4 lysozyme–ligand complex using GROMACS, AMBER99SB-ILDN, and GAFF/ACPype ligand parameters |
| W-10 | [Mutation Free Energy (pmx, non-equilibrium TI)](workflows/bioexcel_building_blocks/w05-mutation-free-energy-calculations/README.md) | Non-equilibrium alchemical mutation free-energy (ΔΔG) via GROMACS + pmx, estimated with CGI/BAR/Jarzynski |
| W-11 | [Protein-Ligand Docking with a Cluster90 Binding Site](workflows/bioexcel_building_blocks/w06-protein-ligand-docking-cluster90/README.md) | AutoDock Vina virtual screening with the docking box inferred from a PDB Cluster90 homolog analysis |
| W-12 | [Protein-Ligand Docking with PDBe Binding Sites](workflows/bioexcel_building_blocks/w07-protein-ligand-docking-pdbe-rest-api/README.md) | AutoDock Vina virtual screening with the docking box located via the PDBe REST API's annotated binding sites |
| W-13 | [Protein-Ligand Docking into an fpocket Cavity](workflows/bioexcel_building_blocks/w08-protein-ligand-docking-fpocket/README.md) | AutoDock Vina virtual screening with the docking box computed directly from fpocket cavity detection |
| W-14 | ~~AMBER Protein MD Setup~~ | Retired: it duplicated [W-05](workflows/bioexcel_building_blocks/w03-amber-md-setup/README.md) task for task |
| W-15 | [AMBER Protein-Ligand Complex MD Setup](workflows/bioexcel_building_blocks/w10-amber-protein-ligand-complex-md-setup/README.md) | AMBER MD setup for a T4 lysozyme–ligand complex with ACPype/GAFF ligand parameterization |
| W-16 | [AMBER Constant-pH MD Setup](workflows/bioexcel_building_blocks/w11-amber-constant-ph-md-setup/README.md) | Constant-pH MD with AmberTools, predicting per-residue pKa values from titratable-residue protonation states |
| W-17 | [DNA Helical Parameters](workflows/bioexcel_building_blocks/w12-dna-helical-parameters/README.md) | Extracts per-base-pair helical parameters and dynamics from a DNA MD trajectory using Curves+/Canal |
| W-18 | [ABC MD Setup](workflows/bioexcel_building_blocks/w13-abc-md-setup/README.md) | Ascona B-DNA Consortium standard protocol for DNA MD system preparation with AmberTools |
| W-19 | [Protein Conformational Ensembles](workflows/bioexcel_building_blocks/w14-protein-conformational-ensembles/README.md) | Generates and compares protein conformational ensembles via CONCOORD, ANM, FlexServ, NOLB, and iMODS |
| W-20 | [Protein Conformational Transitions](workflows/bioexcel_building_blocks/w15-protein-conformational-transitions/README.md) | Computes a conformational transition pathway between two protein states using GOdMD |
| W-21 | [Macromolecular Coarse-Grained Flexibility](workflows/bioexcel_building_blocks/w16-macromolecular-coarse-grained-flexibility/README.md) | FlexServ flexibility analysis (BD/DMD/NMA ensembles + PCA) from a single static structure |
| W-22 | [Classical Molecular Interaction Potentials](workflows/bioexcel_building_blocks/w17-classical-molecular-interaction-potentials/README.md) | CMIP interaction-potential grids and protein-ligand/protein-protein interaction energies |
| W-23 | [Molecular Structure Checking](workflows/bioexcel_building_blocks/w18-molecular-structure-checking/README.md) | Structure-quality checking and repair pipeline (Modeller + AMBER minimization) ahead of MD |
| W-24 | [HADDOCK3 Protein-Protein Docking](workflows/bioexcel_building_blocks/w19-haddock3-protein-protein-docking/README.md) | Antibody-antigen information-driven docking with HADDOCK3, scored against a reference complex |
| W-25 | [AutoEncoders for MD Analysis](workflows/bioexcel_building_blocks/w20-autoencoders-md-analysis/README.md) | Trains an AutoEncoder on MD trajectories for feature extraction and PLUMED collective-variable export |
| W-26 | [Protein-Membrane MD Analysis](workflows/bioexcel_building_blocks/w21-protein-membrane-md-analysis/README.md) | Membrane MD analysis: leaflet identification, bilayer thickness, order parameters, area per lipid, pore radius |
| W-30 | [Cavity-Guided Virtual Screening](workflows/bioexcel_building_blocks/w22-cavity-guided-virtual-screening/README.md) | fpocket cavity detection feeding an AutoDock Vina screen of a ligand library, ranked by affinity |
| W-31 | [Cavity Analysis](workflows/bioexcel_building_blocks/w23-cavity-analysis/README.md) | fpocket cavity detection and ranking across a conformational ensemble |

### Bioinformatics

| ID | Workflow | Description |
|---|---|---|
| W-43 | [Influenza Segments Starter](workflows/bioinformatics/w01-flu-segments-starter/README.md) | Influenza segment FASTA → header parsing, QC, longest-ORF translation and an HTML report. |

### nf-core Ports

Native Horus ports of nf-core pipelines, with the same containers, command lines and resources as the Nextflow original.

| ID | Workflow | Run | Description |
|---|---|---|---|
| W-48 | [nf-core/demo](workflows/nf-core-ports/w01-demo/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-demo-a0c7ab?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/demo 1.2.0 as native tasks: FastQC and seqtk per sample as `horus_map` stages, then a MultiQC report |
| W-49 | [nf-core/rnaseq](workflows/nf-core-ports/w02-rnaseq/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-rnaseq-53d4f3?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/rnaseq 3.27.0 test route as native tasks: TrimGalore, BBSplit, STAR + Salmon and Salmon pseudo-alignment, RSeQC, Qualimap and bigWigs per sample, then tximport and MultiQC |
| W-50 | [nf-core/sarek](workflows/nf-core-ports/w03-sarek/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-sarek-83e8dd?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/sarek 3.12.0 test route as native tasks: bwa mem per lane, GATK MarkDuplicates and BQSR, Strelka germline calling, CRAM and VCF QC, then MultiQC |
| W-51 | [nf-core/scrnaseq](workflows/nf-core-ports/w04-scrnaseq/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-scrnaseq-9d405f?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/scrnaseq 4.2.0 test route as native tasks: FastQC and STARsolo per sample, h5ad, Seurat and SCE conversion per matrix, then MultiQC |
| W-52 | [nf-core/atacseq](workflows/nf-core-ports/w05-atacseq/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-atacseq-d98a7d?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/atacseq 2.1.2 test route as native tasks: TrimGalore and BWA per run, library and replicate merging, BAM filtering, deepTools, MACS2 broad peaks, HOMER, consensus peaks with featureCounts and DESeq2 QC, ataqv, then MultiQC |
| W-53 | [nf-core/chipseq](workflows/nf-core-ports/w06-chipseq/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-chipseq-88e347?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/chipseq 2.1.0 test route as native tasks: BWA, Picard and BAMTools filtering, MACS3 broad peaks with HOMER annotation, consensus peaks with featureCounts and DESeq2 QC, then MultiQC |
| W-54 | [nf-core/fetchngs](workflows/nf-core-ports/w07-fetchngs/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-fetchngs-611941?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/fetchngs 1.13.0 test route as native tasks: run metadata from ENA and NCBI per id, reads over FTP or through sra-tools per run, then an nf-core samplesheet |
| W-55 | [nf-core/ampliseq](workflows/nf-core-ports/w08-ampliseq/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-ampliseq-2cba49?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/ampliseq 3.1.0 test route as native tasks: Cutadapt and DADA2 per sample and run, VSEARCH, decontam and Barrnap filters, DADA2 and QIIME2 taxonomy, QIIME2 diversity and ANCOM-BC fan-outs, MultiQC and the summary report |
| W-56 | [nf-core/mag](workflows/nf-core-ports/w09-mag/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-mag-dba18d?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/mag 5.5.0 test route as native tasks: read QC, MEGAHIT and metaSPAdes, MetaBAT2, MaxBin2 and SemiBin2 binning, then BUSCO, CAT, GTDB-Tk and Prokka per bin, the bin summary and MultiQC |
| W-57 | [nf-core/viralrecon](workflows/nf-core-ports/w10-viralrecon/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-viralrecon-702d5d?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/viralrecon 3.0.0 test route as native tasks: fastp, Kraken2, Bowtie2, iVar variants, SnpEff, Freyja, a BCFtools consensus with Nextclade and Pangolin, SPAdes and Unicycler assemblies per sample, then QUAST and MultiQC |
| W-58 | [nf-core/taxprofiler](workflows/nf-core-ports/w11-taxprofiler/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-taxprofiler-7ee6e5?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/taxprofiler 2.0.1 test route as native tasks: read QC, host removal and run merging, then eleven profilers per sample and database, Krona, taxpasta and MultiQC |
| W-59 | [nf-core/methylseq](workflows/nf-core-ports/w12-methylseq/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-methylseq-87aba0?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/methylseq 4.2.0 test route as native tasks: TrimGalore, Bismark align, deduplicate and methylation extractor per sample, then Bismark summary and MultiQC |
| W-68 | [nf-core/bacass](workflows/nf-core-ports/w13-bacass/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-bacass-816bf0?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | nf-core/bacass 2.7.0 test route as native tasks: FastQC, fastp and a Unicycler assembly per sample, then BUSCO and Prokka per assembly, QUAST over all assemblies and MultiQC with the assembly-metrics tables |

### Community Nextflow Ports

Native Horus ports of community Nextflow pipelines outside nf-core, with the same containers, command lines and resources as the Nextflow original.

| ID | Workflow | Run | Description |
|---|---|---|---|
| W-69 | [sanger-tol/sequencecomposition](workflows/community-ports/w01-sequencecomposition/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/sanger-tol-sequencecomposition-669c18?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | sanger-tol/sequencecomposition 1.3.0 test route as native tasks: fasta_windows base and k-mer composition over fixed windows of an assembly, then bgzip and tabix-indexed bedGraph tracks |
| W-70 | [PGS Catalog Calculator](workflows/community-ports/w02-pgsc-calc/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/pgs-catalog-calculator-50dc7f?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | pgscatalog/pgsc_calc 2.3.0 test route as native tasks: scoring file formatting, PLINK 2 variant relabelling and matching per target, scoring per file, aggregation and the Quarto report |
| W-71 | [phac-nml/speciesabundance](workflows/community-ports/w03-speciesabundance/README.md) | [![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/phac-nml-speciesabundance-ccd1ea?utm_source=github&utm_medium=readme&utm_campaign=run-badge) | phac-nml/speciesabundance 2.3.0 test route as native tasks: fastp, Kraken2, Bracken, the unclassified-read adjustment, top-N species and Krona per sample, then a merged table and a failure report |

### Chemistry

| ID | Workflow | Description |
|---|---|---|
| W-45 | [UMA Nitro Molecular Dynamics](workflows/chemistry/w01-uma-nitro-md/README.md) | Relax any structure and run NVT MD with Meta's UMA potential in its fast single-GPU UMA Nitro mode; reports the mode that ran and ns/day |
| W-72 | [OrbMol Peptide MD](workflows/chemistry/w02-orbmol-peptide-md/README.md) | Solvate a peptide (CLN025 chignolin by default) and run explicit-water NVT MD with Orbital's open OrbMol-v2 potential; tracks Cα RMSD to the input fold, radius of gyration and native contacts |
| W-74 | [CREST Conformer Ensembles](workflows/chemistry/w03-crest-conformer-ensembles/README.md) | Boltzmann-weighted conformer ensembles for a folder of molecules: CREST 3 iMTD-GC at GFN-FF, GFN2-xTB re-optimisation in ALPB solvent, CREGEN and a summary table per molecule |
| W-91 | [PySCF Batch DFT](workflows/chemistry/w04-pyscf-batch-dft/README.md) | DFT energies, HOMO-LUMO gaps and dipoles for a folder of molecules with PySCF 2.15, on a CPU node or an NVIDIA L4 GPU with GPU4PySCF |
| W-93 | [cpptraj Batch Trajectory Analysis](workflows/chemistry/w05-cpptraj-batch-analysis/README.md) | RMSD, RMSF, radius of gyration, hydrogen bonds and clusters for every system in a folder of MD trajectories, with cpptraj from AmberTools 26 |
| W-94 | [NAMD Run Report](workflows/chemistry/w06-namd-run-report/README.md) | One report over many NAMD runs from their logs and trajectories: energy, temperature, pressure and volume traces, equilibration numbers, ns/day, warnings, RMSD, RMSF and radius of gyration |

### Materials

| ID | Workflow | Description |
|---|---|---|
| W-60 | [Equation of State](workflows/materials/w01-mlff-eos/README.md) | Relax a crystal, relax it at a range of volumes in parallel, and fit the equation of state (V0, B0, B') with an ML potential |
| W-61 | [Elastic Tensor](workflows/materials/w02-mlff-elastic/README.md) | Apply strain deformations in parallel and fit the full elastic tensor, bulk and shear moduli with an ML potential |
| W-62 | [Phonons](workflows/materials/w03-mlff-phonons/README.md) | Phonon band structure, DOS and thermal properties from phonopy displacements computed in parallel with an ML potential |
| W-63 | [Grüneisen Parameters](workflows/materials/w04-mlff-gruneisen/README.md) | Phonons at three volumes in parallel, then mode Grüneisen parameters with phonopy and an ML potential |
| W-64 | [Quasi-Harmonic Approximation](workflows/materials/w05-mlff-qha/README.md) | Phonons across an equation-of-state volume range, then thermal expansion and Gibbs energy with phonopy QHA |
| W-65 | [MPMorph Amorphous Structures](workflows/materials/w06-mlff-mpmorph/README.md) | Build amorphous or liquid structures from a composition: MD per volume in parallel, equilibrium density, production MD and quench |
| W-66 | [ApproxNEB Ion Migration](workflows/materials/w07-mlff-approxneb/README.md) | Migration barriers for a working ion in a host lattice with ApproxNEB, every image relaxed in parallel with an ML potential |
| W-67 | [Relax and Stability Screen](workflows/materials/w08-mlff-relax-screen/README.md) | Relax a structure library in parallel with an ML potential and rank it by energy above the convex hull |
| W-76 | [LAMMPS EAM Temperature Sweep](workflows/materials/w09-lammps-eam-temperature-sweep/README.md) | Heating, cooling and solid-liquid coexistence NPT runs with LAMMPS at every temperature in parallel: melting point bracket, thermal expansion, heat capacity and diffusion from an EAM potential |
| W-77 | [XRD Batch](workflows/materials/w10-xrd-batch/README.md) | Peaks, d-spacings, Scherrer and Williamson-Hall crystallite sizes and a journal-style figure for every powder XRD scan in a folder, with Praxis |
| W-78 | [Battery Cycling Batch](workflows/materials/w11-battery-cycling-batch/README.md) | Capacity fade, cycle life, coulombic efficiency and dQ/dV for every Bio-Logic cell file in a folder, with Praxis and galvani |
| W-79 | [EIS Circuit Fit Sweep](workflows/materials/w12-eis-circuit-fit-sweep/README.md) | Lin-KK check, equivalent-circuit fit and Nyquist and Bode figures for every impedance spectrum in a folder, with Praxis and impedance.py |
| W-80 | [QE Convergence Sweep](workflows/materials/w13-qe-convergence-sweep/README.md) | Cutoff and k-point convergence for every structure in a folder with Quantum ESPRESSO 7.6 and SSSP: one pw.x SCF per cutoff and per mesh in parallel, energy, force and stress errors, and the cheapest settings within your thresholds |
| W-81 | [QE Equation of State](workflows/materials/w14-qe-equation-of-state/README.md) | pw.x at every volume in parallel for each structure in a folder, then a Birch-Murnaghan fit for V0, B0, B0' and the lattice constant, with Quantum ESPRESSO 7.6 and SSSP |
| W-83 | [XPS Batch](workflows/materials/w15-xps-batch/README.md) | Binding-energy calibration, Shirley areas, atomic % and a figure for every region of every VAMAS file in a folder, with vamas |
| W-84 | [Vibrational Spectra Batch](workflows/materials/w16-vibrational-spectra-batch/README.md) | CSV, arPLS baseline, peak table and figure for every Raman and IR file in a folder (WDF, SPA, SPC, OPUS, JCAMP-DX), with SpectroChemPy and pybaselines |
| W-85 | [Thermal Analysis Batch](workflows/materials/w17-thermal-analysis-batch/README.md) | DSC onsets, peaks, enthalpies and Tg and TGA mass-loss steps for every NETZSCH, TA Instruments or text-export run in a folder, with pyngb |
| W-86 | [QE Bands and DOS](workflows/materials/w18-qe-bands-dos/README.md) | Band structure along the SeeK-path path, total and projected DOS and the band gap with its k-points for every structure in a folder, with Quantum ESPRESSO 7.6, SSSP and SeeK-path |
| W-87 | [CP2K Cutoff Convergence](workflows/materials/w19-cp2k-cutoff-convergence/README.md) | The cheapest CUTOFF and REL_CUTOFF for every structure in a folder with CP2K 2026.2: one Quickstep single point with forces per value as maps, energy and force errors against the densest setting, and the multigrid counts |

### Engineering

| ID | Workflow | Description |
|---|---|---|
| W-89 | [OpenFOAM Parameter Sweep](workflows/engineering/w01-openfoam-parameter-sweep/README.md) | The Schäfer-Turek cylinder in a channel at several Reynolds numbers in parallel (ESI v2606, pimpleFoam), then drag, lift, Strouhal number and pressure difference per Re, compared with the benchmark |
| W-90 | [OpenFOAM Mesh Convergence](workflows/engineering/w02-openfoam-mesh-convergence/README.md) | The same cylinder on three or more meshes in parallel at one time step, plus a half-step check, then observed order, extrapolated value and grid convergence index for drag, lift and pressure difference |

### AI

| ID | Workflow | Description |
|---|---|---|
| W-28 | [LLM From Scratch - Pretrain, SFT & Eval](workflows/ai/w01-train-llm/README.md) | Clone a from-scratch Transformer repo, tokenize Pile/instruction data, pretrain, SFT, and evaluate GSM8K accuracy |
| W-29 | [Tiny LLM From Scratch - TinyStories Pretrain & Sample](workflows/ai/w02-tiny-llm/README.md) | Pretrain a small from-scratch Transformer on TinyStories (not the 900GB Pile) and sample a generated story |
| W-46 | [Bank Transaction Categoriser - Fine-tune & Compare Runs](workflows/ai/w03-transaction-categoriser/README.md) | Fine-tune a small pretrained encoder to classify card transactions into spending categories; one report per run (metrics, confusion matrix, time, hardware, hyperparameters) for side-by-side comparison |
| W-73 | [Fine-tune an LLM on Your Own Data with QLoRA](workflows/ai/w04-llm-qlora-finetune/README.md) | QLoRA fine-tune of an open LLM (Qwen2.5-0.5B-Instruct) on your own JSONL on an L4 GPU, base vs fine-tuned on held-out examples, and a downloadable LoRA adapter |
| W-75 | [DDP Scaling Test with Checkpoint and Resume](workflows/ai/w05-ddp-scaling/README.md) | Train a small Transformer with PyTorch DDP through torchrun at 1, 2 and 4 processes (gloo) and on one L4 GPU (NCCL), checkpoint and resume each run with torch.distributed.checkpoint, and get the tokens/s scaling table |
| W-82 | [vLLM Batch Generation](workflows/ai/w06-vllm-batch-generation/README.md) | Run a JSONL of prompts through an open LLM with vLLM 0.35 on an L4 GPU, sharded over a map, with replies held to a JSON schema, outputs in input order and tokens per second per shard |
| W-92 | [vLLM Quantization Compare](workflows/ai/w07-vllm-quant-compare/README.md) | BF16, FP8 and 4-bit variants of one model through vLLM 0.35 on an L4 GPU with the same prompts: load time, weights, KV cache, tokens per second, cost and agreement with the BF16 replies |

### Omics

| ID | Workflow | Description |
|---|---|---|
| W-42 | [Engin Strain-to-Scale](workflows/omics/w01-engin-strain-to-scale/README.md) | Which host, which route, and what to run next for a bioprocess target, via Engin's three independent decision-aid CLIs, merged into one calibrated decision brief |

### Clinical Trials

| ID | Workflow | Description |
|---|---|---|
| W-40 | [Protocol Stress-Test](workflows/clinical-trials/w01-protocol-stress-test/README.md) | A public trial's eligibility criteria as computable rules on a Synthea population; thousands of protocol variants fanned out to rank criteria by the patients and diversity they cost |

### Engine Showcases

Small, self-contained workflows that demonstrate horus-runtime engine
features rather than a science domain.

| ID | Workflow | Description |
|---|---|---|
| W-06 | [Fan-out / Map / Gather](workflows/engine-showcases/w01-fanout-map-gather/README.md) | Split a collection into batches, run a `horus_map` stage over them concurrently, gather N results into one folder |
| W-07 | [Programmatic Dynamic DAG](workflows/engine-showcases/w02-programmatic-dynamic-dag/README.md) | A task generates downstream tasks at runtime from the data it reads, via `add_task`/`expand` |
| W-08 | [Bounded Loop (Range Map)](workflows/engine-showcases/w03-loop-map/README.md) | Run N deterministic iterations as a `horus_map` over a generated index list and gather the results |
| W-27 | [Subworkflow Reuse](workflows/engine-showcases/w04-subworkflow-reuse/README.md) | Inline a child workflow into the parent with `sub:`, reusing one YAML-anchored body across two instances |
| W-41 | [Execution Path Coverage](workflows/engine-showcases/w05-execution-path-coverage/README.md) | One measurable task per execution mechanism as an acceptance harness for per-task resource measurement |

## Contributing

See [CONTRIBUTING.md](./CONTRIBUTING.md) for how to add new workflows or improve existing ones.

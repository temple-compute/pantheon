# W-69 · sanger-tol/sequencecomposition (native port)

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/sanger-tol-sequencecomposition-669c18?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Base and k-mer composition of a genome assembly over fixed windows: a native port of sanger-tol/sequencecomposition 1.3.0 by Matthieu Muffato and the Wellcome Sanger Institute Tree of Life team (MIT license).

![Domain: community ports](https://img.shields.io/badge/domain-community--ports-green)

## Overview

Runs the route `nextflow run sanger-tol/sequencecomposition -r 1.3.0 -profile test,docker` takes, as Horus tasks with the same containers, rendered command lines and per-process cpus/memory: the assembly is decompressed and indexed, fasta_windows measures GC, base and k-mer content over fixed windows, and every column and k-mer table listed in the pipeline's `assets/fasta_windows.csv` is written as a bgzip-compressed, tabix-indexed track. The workflow has 5 tasks. Every task runs on one managed m7i.large node (2 vCPU, 8 GiB, the `node` target) that Temple Compute OS provisions for the run and removes after it. To run it on your own machine, set `node` to `{kind: local}` and install the plugins with `pip install 'horus-runtime[all]'`.

## Pipeline

```
fetch_fasta        URL or local path ──► work/download/
gunzip             ──► work/fasta/<assembly>.fasta
samtools_faidx     ──► work/faidx/<assembly>.fasta.fai
fastawindows       window_size ──► work/fasta_windows/ (frequency and k-mer tables)
bgziptabix         one track per assets/fasta_windows.csv row ──► results/base_content/k1..k4/
```

## Inputs / Outputs

- Input: `fasta`, the test profile's assembly (GCA_927399515.2, *Laetiporus sulphureus*, gzipped FASTA from NCBI). A URL or a local path, gzipped or plain.
- `results/base_content/k1/`: per-window GC, GC and AT skew, A, C, G, T and N content and Shannon entropy as `<assembly>.<column>.<window>.bedGraph.gz` tracks, and the mononucleotide table, each bgzipped with its tabix and bgzip indexes.
- `results/base_content/k2/` to `k4/`: the CpG track and the di-, tri- and tetranucleotide count tables with their Shannon entropy tracks, indexed the same way.

All 68 output files are byte-identical to the Nextflow run's. Nextflow's `pipeline_info/` (execution report, timeline, software versions) comes from Nextflow run metadata and is not reproduced.

Same machine (16 cores), warm image cache, wall clock: Nextflow 26 s, Horus 11.7 s.

On Temple Compute OS the test profile runs end to end in 2 min 14 s, the node's start-up included, on one m7i.large node, for under one cent.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `fasta` | the test assembly URL | Assembly, URL or path (`--fasta`) |
| `window_size` | `1000` | Window length in bp (`--window_size`) |
| `fasta_windows_csv` | `upstream/assets/fasta_windows.csv` | Columns and k-mer tables to export, the pipeline's own list (MIT) |

## References

- sanger-tol/sequencecomposition: https://github.com/sanger-tol/sequencecomposition (MIT; `upstream/`), https://doi.org/10.5281/zenodo.14358108
- fasta_windows: https://github.com/tolkit/fasta_windows
- SAMtools and HTSlib: Danecek et al. (2021), GigaScience 10(2):giab008, https://doi.org/10.1093/gigascience/giab008

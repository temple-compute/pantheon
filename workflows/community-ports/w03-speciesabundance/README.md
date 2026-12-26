# W-71 · phac-nml/speciesabundance (native port)

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/phac-nml-speciesabundance-ccd1ea?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Species abundance from short reads with Kraken2 and Bracken: a native port of phac-nml/speciesabundance 2.3.0 by Aaron Petkau, Eric Marinier, Kyla Cochrane and Steven Sutcliffe, Public Health Agency of Canada National Microbiology Laboratory (MIT license).

![Domain: community ports](https://img.shields.io/badge/domain-community--ports-green)

## Overview

Runs the route `nextflow run phac-nml/speciesabundance -r 2.3.0 -profile test,docker` takes, as Horus tasks with the same containers, rendered command lines and per-process cpus/memory: fastp trimming, Kraken2 classification and Bracken re-estimation per sample, the pipeline's adjustment for unclassified reads, the top species per sample and a Krona chart, then the merged top-species table and the failure report. Per-sample steps are `horus_map` stages. The workflow has 10 tasks (7 maps). Every task runs on one managed m7i.large node (2 vCPU, 8 GiB, the `node` target) that Temple Compute OS provisions for the run and removes after it. To run it on your own machine, set `node` to `{kind: local}` and install the plugins with `pip install 'horus-runtime[all]'`.

A sample that fails fastp, Kraken2 or Bracken drops out of the later steps and is listed in `failures_report.csv`, as the pipeline's `errorStrategy 'ignore'` does; the run completes as long as one sample gets through.

## Variants

- `workflow.chained.yaml`: per-sample maps after fastp set `chain: true`, so a sample moves to its next step without waiting for the others, with the same outputs.

## Pipeline

```
stage_samples       samplesheet.csv ──► work/samples/<id>/ (meta.env, reads, reads.txt)
fastp_trim          per sample ──► results/fastp/<id>/ (trimmed reads, JSON and HTML reports)
kraken2_classify    per sample, database ──► results/kraken2/<id>/ (read classifications, report)
bracken_estimate    per sample ──► results/bracken/<id>/ (Bracken report and abundances)
adjust_bracken      per sample ──► results/adjust/<id>/ (abundances and report with unclassified reads)
top_n_species       per sample ──► results/top/<id>/<id>_S_top_5.csv
bracken2krona       per sample ──► results/bracken2krona/<id>/
krona_chart         per sample ──► results/krona/<id>/<id>.krona.html
csvtk_concat        ──► results/csvtk/merged_topN.csv
failure_check       ──► results/failure/failures_report.csv
```

## Inputs / Outputs

- Input: `examples/samplesheet.csv` (`sample,sample_name,fastq_1,fastq_2`), the test profile's three samples from nf-core/test-datasets (two paired-end, one single-end). Reads are URLs or paths relative to the samplesheet. Sample ids follow the pipeline's rules: `sample_name` with unsafe characters replaced, else `sample`, and repeated ids get `_<sample>` appended.
- Input: `database`, the pipeline's test Kraken2 and Bracken database (`upstream/tests/data/minidb`, 18 MB).
- `results/csvtk/merged_topN.csv`: the top species of every sample in one table.
- `results/adjust/`, `results/top/`: abundances including unclassified reads, and the top species per sample.
- `results/fastp/`, `results/kraken2/`, `results/bracken/`, `results/bracken2krona/`, `results/krona/`: per-tool outputs per sample.
- `results/failure/failures_report.csv`: samples that failed and the step where they failed.

All 35 tables, reports and read files are byte-identical to the Nextflow run's. The fastp HTML reports differ only in their timestamp, and the Krona charts hold the same records in a different order, which Krona changes from run to run. A samplesheet with one corrupt FASTQ gives the same `failures_report.csv` and `merged_topN.csv` as Nextflow. Each per-sample folder also holds the sample's `meta.env`. Nextflow's `pipeline_info/` and the IRIDA Next `iridanext.output.json.gz` come from Nextflow run metadata and a Nextflow plugin, and are not reproduced.

Same machine (16 cores), warm image cache, wall clock: Nextflow 14 s, Horus 9.0 s, Horus chained 5.7 s.

On Temple Compute OS the test profile runs end to end in 4 min 21 s, the node's start-up included, on one m7i.large node, for under one cent.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `samplesheet` | `examples/samplesheet.csv` | Samples and their reads (`--input`) |
| `database` | `upstream/tests/data/minidb/` | Kraken2 database with Bracken's `database<read_len>mers.kmer_distrib` (`--database`) |
| `taxonomic_level` | `S` | Bracken level: S, G, O, F, P or K (`--taxonomic_level`) |
| `top_n` | `5` | Species kept per sample (`--top_n`) |
| `read_len` | `100` | Read length of the Bracken distribution (`--read_len`) |
| `adjust_py`, `top_n_py` | `upstream/bin/` | The pipeline's scripts (MIT) |

## References

- phac-nml/speciesabundance: https://github.com/phac-nml/speciesabundance (MIT; `upstream/`). The two scripts in `upstream/bin/` are adapted there from BCCDC-PHL work by Dan Fornika (Apache-2.0).
- Kraken2: Wood et al. (2019), Genome Biol 20:257, https://doi.org/10.1186/s13059-019-1891-0
- Bracken: Lu et al. (2017), PeerJ Comput Sci 3:e104, https://doi.org/10.7717/peerj-cs.104
- fastp: Chen et al. (2018), Bioinformatics 34(17):i884, https://doi.org/10.1093/bioinformatics/bty560
- Krona: Ondov et al. (2011), BMC Bioinformatics 12:385, https://doi.org/10.1186/1471-2105-12-385
- KrakenTools: Lu et al. (2022), Nat Protoc 17:2815, https://doi.org/10.1038/s41596-022-00738-y
- csvtk: https://github.com/shenwei356/csvtk

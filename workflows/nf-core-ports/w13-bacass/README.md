# W-68 · nf-core/bacass (native port)

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/nf-core-bacass-816bf0?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Bacterial genome assembly and annotation from short reads: a native port of nf-core/bacass 2.7.0.

![Domain: nf-core ports](https://img.shields.io/badge/domain-nf--core--ports-green)

## Overview

Runs the route `nextflow run nf-core/bacass -r 2.7.0 -profile test,docker` takes, as Horus tasks with the same containers, rendered command lines and per-process cpus/memory: FastQC on raw and trimmed reads, fastp, a Unicycler assembly per sample, QUAST over every assembly, BUSCO and Prokka per assembly, and the pipeline's two-pass MultiQC with its assembly-metrics tables. Per-sample steps are `horus_map` stages over a list of sample meta files. The workflow has 10 tasks (7 maps). Every task runs on one managed m7i.xlarge node (4 vCPU, 16 GiB, the `node` target) that Temple Compute OS provisions for the run and removes after it. To run it on your own machine, set `node` to `{kind: local}` and install the plugins with `pip install 'horus-runtime[all]'`.

## Variants

- `workflow.chained.yaml`: per-sample maps after fastp set `chain: true`, so a sample moves to its next step without waiting for the others, with the same outputs. Needs horus-runtime 0.9.0 or later.

## Pipeline

```
stage_samples              URLs or a local mirror ──► work/reads/<id>/, work/samples/<id> (runs of one sample concatenated, as CAT_FASTQ does)
fastqc_raw, fastp          per sample ──► results/reads_qc/shortreads/fastqc/raw/, results/reads_qc/shortreads/fastp/
fastqc_trim                per sample ──► results/reads_qc/shortreads/fastqc/trimmed/
unicycler                  per sample ──► results/assembly/unicycler/ (<id>-unicycler.scaffolds.fa.gz, .assembly.gfa.gz, .unicycler.log)
quast                      all assemblies ──► results/assembly_qc/quast/overall/report/
busco                      per assembly, bacteria_odb10 ──► results/assembly_qc/busco/
gunzip, prokka             per assembly ──► results/annotation/prokka/<id>-unicycler/
multiqc                    ──► results/multiqc/multiqc_report.html, *_assembly_metrics.csv
```

## Inputs / Outputs

- Input: `examples/samplesheet.tsv`, the test profile samplesheet (`ID, R1, R2, LongFastQ, Fast5, GenomeSize`: two paired-end samples from nf-core/test-datasets, one of them in two runs). Rows sharing an ID are concatenated in row order, as CAT_FASTQ does.
- Set `input_mirror` to a folder with local copies of the reads to skip the downloads.
- `results/assembly/unicycler/`: scaffolds, assembly graph and Unicycler log per sample.
- `results/assembly_qc/`: the QUAST report over all assemblies and BUSCO summaries per assembly.
- `results/annotation/prokka/`: the Prokka annotation per assembly (GFF, GenBank, proteins, feature tables).
- `results/multiqc/`: the MultiQC report, its data tables and the per-sample assembly-metrics CSV.

FastQC data, fastp reports and trimmed reads, Unicycler scaffolds and assembly graphs, the QUAST report, BUSCO summaries, the Prokka annotation (proteins, genes, contigs, feature tables, GFF) and the MultiQC tables and assembly-metrics CSVs are identical to the Nextflow run's. Logs and BUSCO summaries name their work folder by absolute path and print their run time, so those lines differ. Nextflow hands QUAST the assemblies in completion order and this port in sample order, so the report columns come in a different order with the same values. The MultiQC report has no software versions, workflow summary or methods sections, which nf-core builds from Nextflow run metadata.

Left out: the long-read and hybrid routes (Nanopolish, Medaka, Canu, Flye, Dragonflye, Miniasm, Autocycler), MEGAHIT, Kraken2, Kmerfinder, PycoQC and the Bakta, DFAST and Liftoff annotators, which the test profile does not run.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `samplesheet` | `examples/samplesheet.tsv` | Samples and their reads (`--input`) |
| `input_mirror` | empty | Folder searched by file name before downloading |
| `prokka_args` | `--fast` | Extra Prokka arguments (`--prokka_args`, as the test profile sets) |
| `busco_lineage` | `bacteria_odb10` | BUSCO lineage, downloaded at run time (`--busco_lineage`) |
| `multiqc_config` | `nfcore/assets/multiqc_config.yml` | The pipeline's MultiQC config |
| `multiqc_to_custom_csv` | `nfcore/bin/multiqc_to_custom_csv.py` | The pipeline's assembly-metrics script |

## Port timeline

Wall-clock time of this port, from a blank folder to output parity, in UTC (2026-12-06):

| Milestone | UTC | Elapsed |
|---|---|---|
| Start: port begun, Nextflow test run launched | 2026-12-06T18:10:29Z | 0 h 00 min |
| YAML first runs (`horus run`, first attempt, ran end to end) | 2026-12-06T18:17:14Z | 0 h 06 min |
| Parity proven against the Nextflow run, negative test included | 2026-12-06T18:44:02Z | 0 h 33 min |
| Done: chained variant at parity, clean second run, PR opened | 2026-12-06T19:16:05Z | 1 h 05 min |

Total: 1.09 hours, including two Nextflow-length runs of the test data (about 30 minutes each, most of it Unicycler).

## References

- nf-core/bacass: https://nf-co.re/bacass/2.7.0 and https://github.com/nf-core/bacass (MIT; `nfcore/`)
- Unicycler: Wick et al. (2017), PLoS Comput Biol 13(6):e1005595, https://doi.org/10.1371/journal.pcbi.1005595
- fastp: Chen et al. (2018), Bioinformatics 34(17):i884, https://doi.org/10.1093/bioinformatics/bty560
- QUAST: Gurevich et al. (2013), Bioinformatics 29(8):1072, https://doi.org/10.1093/bioinformatics/btt086
- BUSCO: Manni et al. (2021), Mol Biol Evol 38(10):4647, https://doi.org/10.1093/molbev/msab199
- Prokka: Seemann (2014), Bioinformatics 30(14):2068, https://doi.org/10.1093/bioinformatics/btu153
- FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- MultiQC: Ewels et al. (2016), Bioinformatics 32(19):3047, https://doi.org/10.1093/bioinformatics/btw354
- nf-core: Ewels et al. (2020), Nat Biotechnol 38:276, https://doi.org/10.1038/s41587-020-0439-x

# W-70 · PGS Catalog Calculator (native port)

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/pgs-catalog-calculator-50dc7f?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Polygenic scores for target genotypes from PGS Catalog scoring files: a native port of pgscatalog/pgsc_calc 2.3.0 by Benjamin Wingfield, Samuel Lambert, Laurent Gil and the PGS Catalog team, University of Cambridge and EMBL-EBI (Apache-2.0 license).

![Domain: community ports](https://img.shields.io/badge/domain-community--ports-green)

## Overview

Runs the route `nextflow run pgscatalog/pgsc_calc -r v2.3.0 -profile test,docker` takes, as Horus tasks with the same containers, rendered command lines and per-process cpus/memory: scoring files are formatted, target variants are relabelled with PLINK 2 and matched against every scoring file per samplesheet row, matches are combined with the minimum-overlap check, PLINK 2 scores each split scoring file, and the scores are aggregated into a table and the pipeline's Quarto report. Per-row steps are `horus_map` stages. The workflow has 8 tasks (2 maps). Every task runs on one managed m7i.large node (2 vCPU, 8 GiB, the `node` target) that Temple Compute OS provisions for the run and removes after it. To run it on your own machine, set `node` to `{kind: local}` and install the plugins with `pip install 'horus-runtime[all]'`.

## Pipeline

```
stage_genomes          samplesheet.csv ──► work/geno/<sampleset>_<chrom>/ (pgen, psam, pvar), work/rows/
format_scorefiles      scorefiles/ ──► work/format/ (pgscatalog-format)
plink2_relabelpvar     per row ──► work/relabelled/ (pvar.zst with chr:pos:ref:alt ids, afreq, vmiss)
match_variants         per row ──► work/matches/ (pgscatalog-match)
match_combine          min_overlap ──► results/match/ (split scoring files, match log, summary)
plink2_score           per scoring file ──► work/scores/ (sscore.zst)
score_aggregate        ──► work/aggregate/aggregated_scores.txt.gz
score_report           ──► results/score/ (aggregated_scores.txt.gz, report.html)
```

## Inputs / Outputs

- Input: `examples/samplesheet.csv` (`sampleset,path_prefix,chrom,format`), the test profile's CINECA synthetic chromosome 22 genotypes as PLINK 2 pfiles, fetched from the pipeline repository at v2.3.0. `path_prefix` is a URL prefix or a path relative to the samplesheet.
- Input: `examples/scorefiles/`, the test profile's PGS001229 chromosome 22 scoring file and its duplicate.
- `results/match/`: matched, split scoring files, the variant match log and the match summary.
- `results/score/`: aggregated scores per sample and scoring file, and the HTML report.

The matched scoring files, match log and aggregated scores have the same content as the Nextflow run's, and the relabelled genotypes and per-file PLINK 2 scores are byte-identical. The match summary has the same rows; pgscatalog-matchmerge writes them in a different order on every run, Nextflow's included. The report shows the same scores and tables; its command section names this workflow instead of the Nextflow command line, and its run timestamp differs. Nextflow's `pipeline_info/` comes from Nextflow run metadata and is not reproduced.

Same machine (16 cores), warm image cache, wall clock: Nextflow 20 s, Horus 9.7 s.

On Temple Compute OS the test profile runs end to end in 3 min 1 s, the node's start-up included, on one m7i.large node, for under one cent.

Left out: ancestry projection against a reference panel, VCF and bfile targets, scoring files fetched by PGS Catalog id, and liftover, which the test profile does not run.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `samplesheet` | `examples/samplesheet.csv` | Target genotypes, one sampleset (`--input`) |
| `scorefiles` | `examples/scorefiles/` | Scoring files (`--scorefile`) |
| `target_build` | `GRCh37` | Genome build of the targets (`--target_build`) |
| `min_overlap` | `0.75` | Minimum share of scoring file variants matched (`--min_overlap`) |
| `keep_ambiguous` | `false` | Keep strand-ambiguous variants (`--keep_ambiguous`) |
| `keep_multiallelic` | `false` | Keep multiallelic variants (`--keep_multiallelic`) |
| `report_assets` | `upstream/assets/report/` | The pipeline's Quarto report template (Apache-2.0) |

## References

- pgsc_calc: https://github.com/PGScatalog/pgsc_calc (Apache-2.0; `upstream/`), https://doi.org/10.5281/zenodo.5970794
- Lambert, Wingfield et al. (2024), Enhancing the Polygenic Score Catalog with tools for score calculation and ancestry normalization, Nat Genet, https://doi.org/10.1038/s41588-024-01937-x
- PGS Catalog: Lambert et al. (2021), Nat Genet 53:420, https://doi.org/10.1038/s41588-021-00783-5
- PLINK 2: Chang et al. (2015), GigaScience 4:7, https://doi.org/10.1186/s13742-015-0047-8

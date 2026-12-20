# W-74 · CREST Conformer Ensembles

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/crest-conformer-ensembles-5d452f?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Boltzmann-weighted conformer ensembles for a folder of molecules: CREST at GFN-FF, reranked with GFN2-xTB in implicit solvent.

![Domain: Chemistry](https://img.shields.io/badge/domain-chemistry-blue)

## Overview

Runs a [CREST](https://github.com/crest-lab/crest) 3.0.2 iMTD-GC conformer search at GFN-FF for every molecule, one parallel task per molecule, then re-optimises the lowest GFN-FF conformers with [xtb](https://github.com/grimme-lab/xtb) 6.8.0 GFN2-xTB in the chosen ALPB solvent, removes duplicates with CREGEN and computes Boltzmann weights. CREST 3.0.2 refuses the one-step `--gfn2//gfnff` mode without `--legacy`, so the reranking is done with the `xtb` binary, one thread per conformer. The workflow has 3 tasks.

## Pipeline

```
stage    check every XYZ, charge and spin                         ──► staged/
search   [map] CREST GFN-FF search, GFN2-xTB/ALPB re-optimisation,
         CREGEN, Boltzmann weights per molecule                   ──► ensembles/<name>/
summary  one row per molecule, ranked conformers per molecule     ──► results/summary.csv, results/report.html
```

## Inputs / Outputs

- `molecules`: a folder of XYZ files, one molecule each. Charge and unpaired electrons go in the comment line as `chrg=1 uhf=0` (default 0 and 0). The examples are four molecules built from SMILES (released as CC0): 2,2'-bipyridine and triphenylphosphine (ligands), the 1-butyl-3-methylimidazolium cation (ionic liquid, `chrg=1`) and biphenyl-4,4'-dicarboxylic acid (MOF linker).
- `ensembles/<name>/conformers_gfn2.xyz`: unique GFN2-xTB conformers, lowest first; each comment line holds the energy (Eh), ΔE (kcal/mol) and Boltzmann weight.
- `ensembles/<name>/lowest.xyz`, `conformers_gfnff.xyz` (the CREST ensemble), `summary.json`, `crest_gfnff.log`, `cregen.log`.
- `results/summary.csv`: per molecule the GFN-FF and GFN2 conformer counts, lowest energy, weight of the lowest conformer, conformers needed for 90% population and the GFN-FF rank of the GFN2 lowest conformer.
- `results/report.html`: the summary and every molecule's ranked conformers.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `molecules` | `examples/molecules/` | Folder of XYZ files |
| `solvent` | `toluene` | ALPB solvent for the search and the reranking, or `none` for gas phase |
| `mode` | `full` | CREST search depth: `full` iMTD-GC, `quick`, `squick` or `mquick` |
| `ewin` | 6 | Energy window (kcal/mol) for the CREST search and for CREGEN |
| `max_rerank` | 20 | Lowest GFN-FF conformers re-optimised with GFN2-xTB |
| `temperature` | 298.15 | Temperature (K) for the Boltzmann weights |

## References

- [CREST](https://github.com/crest-lab/crest) and its [documentation](https://crest-lab.github.io/crest-docs/); Pracht, Bohle, Grimme, [PCCP 2020, 22, 7169](https://doi.org/10.1039/C9CP06869D); Pracht et al., [J. Chem. Phys. 2024, 160, 114110](https://doi.org/10.1063/5.0197592)
- [xtb](https://github.com/grimme-lab/xtb) and its [documentation](https://xtb-docs.readthedocs.io/); GFN2-xTB: Bannwarth, Ehlert, Grimme, [JCTC 2019, 15, 1652](https://doi.org/10.1021/acs.jctc.8b01176)
- GFN-FF: Spicher, Grimme, [Angew. Chem. Int. Ed. 2020, 59, 15665](https://doi.org/10.1002/anie.202004239)
- ALPB: Ehlert, Stahn, Spicher, Grimme, [JCTC 2021, 17, 4250](https://doi.org/10.1021/acs.jctc.1c00471)
- Example molecules: built from SMILES with RDKit (ETKDG + MMFF), released as CC0

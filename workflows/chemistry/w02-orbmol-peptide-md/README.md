# W-72 · OrbMol Peptide MD

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/orbmol-peptide-md-b90cf1?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Solvate a peptide, run explicit-water molecular dynamics with Orbital's open OrbMol-v2 potential, and track its fold.

![Domain: Chemistry](https://img.shields.io/badge/domain-chemistry-blue)

## Overview

Every atom, peptide and water alike, moves under [OrbMol-v2](https://huggingface.co/Orbital-Materials/orbmol-v2) (orb-models 0.7.0, Orbital, Apache-2.0), a conservative potential trained on OMol25 and OPoly26 at the ωB97M-V/def2-TZVPD level, with learned charges and particle-mesh-Ewald electrostatics. The example is chignolin CLN025 (PDB 5AWL), the ten-residue β-hairpin from Orbital's OrbMol-v4 post, at 340 K from its crystal fold, scored as the post scores it: Cα RMSD to 5AWL, folded below 2 Å. The workflow has 4 tasks. Every task runs on one managed g6.xlarge node (4 vCPU, 16 GiB, one NVIDIA L4, the `node` target) that Temple Compute OS provisions for the run and removes after it. To run it on your own machine, set `node` to `{kind: local}` and install the plugins with `pip install 'horus-runtime[all]'`.

## Pipeline

```
prepare   PDBFixer hydrogens (pH 7), OpenMM water box + ions ──► results/system.xyz, protein.pdb
relax     FIRE relaxation with OrbMol-v2                       ──► results/relaxed.xyz
md        Langevin NVT with OrbMol-v2                          ──► results/trajectory.xyz, thermo.csv, md_summary.json
analyze   Cα RMSD, Rg, native contacts Q, plots                ──► results/analysis.csv, report.html
```

## Inputs / Outputs

- `peptide`: a PDB file of the peptide in its reference (folded) conformation. Waters and ligands are dropped, missing atoms and hydrogens are added, and Na+/Cl- neutralise the box. The fold metrics are measured against this structure.
- `results/trajectory.xyz`: one frame every `save_every` steps (positions, cell). It opens as a playable trajectory in the built-in Mol* viewer.
- `results/thermo.csv`: `step, time_ps, epot_eV, ekin_eV, etot_eV, temperature_K`.
- `results/md_summary.json`: model, device, atoms, steps, `s_per_step`, `ns_per_day`.
- `results/analysis.csv`: `frame, time_ps, rmsd_ca_A, rg_A, q_native` per frame. Q follows Best, Hummer & Eaton (2013).
- `results/report.html`: the share of frames that stay folded, the final RMSD, Q and Rg, their time series, and temperature and energy.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `peptide` | `examples/5awl.pdb` | Peptide structure (CLN025 chignolin) |
| `padding_A` | 8 | Water between the peptide and the box edge (Å); about 2,500 atoms for chignolin |
| `relax_steps` | 200 | Maximum FIRE steps; 0 skips the relaxation |
| `fmax` | 0.05 | Relaxation force threshold (eV/Å) |
| `temperature_K` | 340 | Thermostat temperature (K) |
| `timestep_fs` | 0.5 | MD timestep (fs) |
| `md_steps` | 20000 | MD steps (10 ps at 0.5 fs) |
| `save_every` | 200 | Steps between trajectory frames, thermo rows and fold metrics |

## References

- [orb-models on GitHub](https://github.com/orbital-materials/orb-models) and [OrbMol-v2 on Hugging Face](https://huggingface.co/Orbital-Materials/orbmol-v2)
- [OrbMol-v4: from atoms to experiment (Orbital)](https://www.orbitalindustries.com/news/blog/orbmol-v4-from-atoms-to-experiment)
- [CLN025 crystal structure, PDB 5AWL](https://www.rcsb.org/structure/5AWL)
- [Best, Hummer & Eaton, native contacts (PNAS 2013)](https://doi.org/10.1073/pnas.1311599110)
- [PDBFixer](https://github.com/openmm/pdbfixer), [OpenMM](https://openmm.org/) and [ASE](https://ase-lib.org/)

# W-91 · PySCF Batch DFT

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/pyscf-batch-dft-1b15a0?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

DFT energies, HOMO-LUMO gaps and dipoles for a folder of molecules with PySCF, on a CPU node or an NVIDIA L4 GPU with GPU4PySCF.

![Domain: Chemistry](https://img.shields.io/badge/domain-chemistry-blue)

## Overview

Runs a density-fitted [PySCF](https://pyscf.org) 2.15.1 Kohn-Sham single point for every molecule, one map task per molecule: RKS for closed shells, UKS when the spin is non-zero, D3(BJ) or D4 dispersion through pyscf-dispersion 1.7.0, and a second-order SCF when DIIS does not converge. With `device` set to `gpu`, the same calculation runs on one NVIDIA L4 with [GPU4PySCF](https://github.com/pyscf/gpu4pyscf) 1.9.4; only the chosen branch and its node start. The workflow has 5 tasks, 3 of which run in a given run.

## Pipeline

```
route        check every XYZ (elements, charge and spin against the electron count)  ──► staged/, route/route.json
dft_cpu      [map] PySCF RKS/UKS single point per molecule on 4 vCPU                 ──► per_molecule/<name>/
summary_cpu  one row per molecule                                                     ──► results/summary.csv, results/report.html
dft_gpu      [map] the same with GPU4PySCF on one L4 (device = gpu)                  ──► per_molecule_gpu/<name>/
summary_gpu  one row per molecule                                                     ──► results_gpu/summary.csv, results_gpu/report.html
```

## Inputs / Outputs

- `molecules`: a folder of XYZ files in Angstrom, one molecule each. Charge and spin go in the comment line as `charge=+1 spin=0`, where spin is 2S, the number of unpaired electrons (default 0 and 0), or in a `<name>.json` sidecar with the same keys. Files with unknown elements, a `charge=` or `spin=` value that is not an integer, or a spin that does not match the electron count are rejected and listed in the report. The examples are water, ammonia, carbon monoxide, formaldehyde and triplet dioxygen at their experimental geometries, and idealised models of the ammonium cation and ferrocene (CC0).
- `per_molecule/<name>/result.json`: energy (Eh), HOMO, LUMO and gap (eV), dipole (Debye) and its components (blank for ions, whose dipole depends on the origin), ⟨S²⟩ for open shells, number of AOs, SCF cycles, solver, SCF and wall time, peak memory (and GPU pool size on the GPU); `pyscf.log` is the PySCF output.
- `results/summary.csv` and `results/report.html` (`results_gpu/` on the GPU): one row per molecule, failed and rejected molecules with their reason.

## Results on the samples

- With the defaults, the seven sample molecules ran in 5 min 28 s on the CPU node, for 0.02 tokens. B3LYP-D3(BJ)/def2-TZVPD dipoles against experiment ([NIST CCCBDB](https://cccbdb.nist.gov/)): water 1.858 D against 1.857 D measured; formaldehyde 2.402 D (2.332 D) and carbon monoxide 0.090 D (0.112 D).
- CPU against L4 at B3LYP-D3(BJ)/def2-TZVP: energies agree within 2e-10 Eh, with the same SCF cycles. Ferrocene's SCF took 14 s on the L4 against 148 s on 4 vCPU. The small molecules ran no faster on the GPU, and the first one pays about 15 s of CUDA start-up.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `molecules` | `examples/molecules/` | Folder of XYZ files |
| `device` | `cpu` | `cpu`: PySCF on an m7i.xlarge (4 vCPU); `gpu`: GPU4PySCF on a g6.xlarge (one NVIDIA L4) |
| `xc` | `b3lyp-d3bj` | Functional with dispersion: B3LYP-D3(BJ), PBE0-D3(BJ), PBE-D3(BJ), r2SCAN-D4, ωB97X-V or B3LYP |
| `basis` | `def2-tzvpd` | def2-SVP, -SVPD, -TZVP, -TZVPD, -TZVPP or -QZVP; def2 ECPs are added for elements from Rb on |
| `grid_level` | 3 | PySCF integration grid level, 0 (coarse) to 9 (fine) |

Each molecule requests 4 vCPU, 14 GB and a 10-minute walltime on CPU (5 minutes on GPU); ferrocene (508 basis functions with def2-TZVPD) takes 3.5 minutes on CPU. The walltime is not an input: for larger molecules or def2-QZVP, test one molecule first, then pick the GPU or raise the map's `walltime` in a copy of the flow.

## References

- [PySCF](https://github.com/pyscf/pyscf) and its [user guide](https://pyscf.org/user/index.html); Sun et al., [WIREs Comput. Mol. Sci. 2018, 8, e1340](https://doi.org/10.1002/wcms.1340); Sun et al., [J. Chem. Phys. 2020, 153, 024109](https://doi.org/10.1063/5.0006074)
- [GPU4PySCF](https://github.com/pyscf/gpu4pyscf); Li, Sun, Zhang, Chan, [arXiv:2407.09700](https://arxiv.org/abs/2407.09700); Wu et al., [arXiv:2404.09452](https://arxiv.org/abs/2404.09452)
- [pyscf-dispersion](https://github.com/pyscf/dispersion) (simple-dftd3 and dftd4)
- def2 basis sets: Weigend, Ahlrichs, [PCCP 2005, 7, 3297](https://doi.org/10.1039/b508541a)
- Example geometries: [NIST CCCBDB](https://cccbdb.nist.gov/), released here as CC0

# W-75 · DDP Scaling Test with Checkpoint and Resume

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/ddp-scaling-test-with-checkpoint-and-resume-9f25b6?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Train a model with PyTorch DDP through torchrun at 1, 2 and 4 processes, checkpoint and resume it with torch.distributed.checkpoint, and get the scaling table.

![Domain: AI](https://img.shields.io/badge/domain-ai-blue)

## Overview

Trains a small character-level Transformer (3.2M parameters) with [PyTorch](https://pytorch.org) 2.16 DistributedDataParallel, launched with `torchrun --standalone`. The scaling runs use the gloo backend at 1, 2 and 4 processes on one CPU node (c7i.4xlarge, 16 vCPU), one run at a time so each has the node to itself; one more run uses NCCL on one NVIDIA L4 GPU (g6.xlarge) with bf16 autocast. Every run trains half its steps, saves a DCP checkpoint, then resumes from it in a second torchrun launch and checks that the restored weights equal the saved ones. Each managed target is one machine, so no run here spans two nodes. The workflow has 4 tasks.

With the defaults on the sample text (run of 20 December 2026), throughput went from 10,289 tokens/s at 1 process to 19,506 at 2 (1.90x, 95% efficiency) and 34,527 at 4 (3.36x, 84%); the L4 ran 210,840 tokens/s over NCCL 2.32.3 at 3.5% MFU (4.2 model TFLOP/s, 0.14 GB peak GPU memory; the model is too small to load the GPU), and every resume restored the weights exactly.

| Processes | Backend | Tokens/s | Speedup | Efficiency | Step time | Loss at step 50 | Loss at step 100 | Task time |
|---|---|---|---|---|---|---|---|---|
| 1 | gloo, CPU | 10,289 | 1.00x | 100% | 199 ms | 2.52 | 2.44 | 36 s |
| 2 | gloo, CPU | 19,506 | 1.90x | 95% | 210 ms | 2.49 | 2.40 | 31 s |
| 4 | gloo, CPU | 34,527 | 3.36x | 84% | 237 ms | 2.48 | 2.35 | 34 s |
| 1 | NCCL, L4, bf16 | 210,840 | | | 9.7 ms | 2.52 | 2.44 | 1 min 14 s |

The whole run costs about 0.22 tokens.

## Pipeline

```
plan    check the process counts, one file per count        ──► plan/
scale   map: torchrun over gloo at each count, save, resume  ──► runs/procs_NN/{train,resume,result}.json, checkpoint/
gpu     torchrun over NCCL on one L4, bf16, save, resume     ──► gpu/{train,resume,result}.json, checkpoint/
report  scaling table and HTML report                        ──► results/scaling.csv, results/report.html
```

## Inputs / Outputs

- `corpus`: plain UTF-8 text the model learns to continue, one character at a time. The sample `examples/pride_and_prejudice.txt` is the first 250 kB of Jane Austen's *Pride and Prejudice* (public domain; Project Gutenberg eBook #1342 with the Project Gutenberg header and licence removed).
- `runs/procs_NN/` and `gpu/`: per run, `train.json` and `resume.json` (tokens/s, step time, losses, weight checksums for that launch), `result.json` (the run's summary) and `checkpoint/` (the DCP checkpoint: one `.distcp` file per rank and `.metadata`).
- `results/scaling.csv`: processes, backend, device, tokens/s, speedup and efficiency against 1 process, step time, losses, checkpoint step and whether the weights were restored exactly.
- `results/report.html`: the same table, the GPU run with its MFU, peak GPU memory and NCCL version.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `corpus` | `examples/pride_and_prejudice.txt` | Training text |
| `process_counts` | `1,2,4` | torchrun process counts on the CPU node, each 1 to 16 |
| `steps` | 100 | Optimizer steps per run; checkpoint at half, then resume |
| `threads_per_process` | 2 | `OMP_NUM_THREADS` per CPU process; counts x threads up to 16 |
| `gpu_peak_tflops` | 121 | Dense BF16 peak of the GPU for MFU (NVIDIA L4) |

## References

- [torchrun (Elastic Launch)](https://docs.pytorch.org/docs/2.16/distributed/elastic/run.html), [DistributedDataParallel](https://docs.pytorch.org/docs/2.16/generated/torch.nn.parallel.DistributedDataParallel.html) and [Distributed Checkpoint](https://docs.pytorch.org/docs/2.16/distributed/checkpoint.html), PyTorch 2.16 documentation
- Chowdhery et al., "PaLM: Scaling Language Modeling with Pathways" (model FLOPs utilization), [arXiv:2204.02311](https://arxiv.org/abs/2204.02311)
- Rajbhandari et al., "ZeRO: Memory Optimizations Toward Training Trillion Parameter Models", [arXiv:1910.02054](https://arxiv.org/abs/1910.02054)
- [NVIDIA L4](https://www.nvidia.com/en-us/data-center/l4/) specifications (121 TFLOPS BF16 dense)
- Jane Austen, *Pride and Prejudice*, [Project Gutenberg eBook #1342](https://www.gutenberg.org/ebooks/1342) (public domain)

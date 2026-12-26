# W-92 · vLLM Quantization Compare

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/vllm-quantization-compare-101776?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Run BF16, FP8 and 4-bit versions of one model through vLLM on your own prompts and get throughput, memory, KV cache, cost and output agreement side by side on the GPU you will pay for.

![Domain: AI](https://img.shields.io/badge/domain-ai-blue)

## Overview

Loads each variant of a model in [vLLM](https://github.com/vllm-project/vllm) 0.35 on the same GPU, one map clone per variant, and sends the same prompts through `LLM.chat` with greedy decoding. Each clone records the download and load time, the weights on the GPU and the KV cache vLLM keeps after its warm-up (from its log), the peak GPU memory, the output tokens per second, the end-to-end time and its cost, and which quantization method and kernel every linear layer runs. A compare task writes one table, bar charts and the agreement of every variant with the reference's replies: the share of matching final answers on questions with one numeric answer (and the accuracy against the true answer), a word-level similarity on free text, and the share of identical replies. A variant vLLM cannot load is dropped and listed; the others are still compared. The sample compares [Qwen3-8B](https://huggingface.co/Qwen/Qwen3-8B) in BF16, the same weights quantized to FP8 at load (`fp8_per_tensor`), [Qwen3-8B-FP8](https://huggingface.co/Qwen/Qwen3-8B-FP8) and [Qwen3-8B-AWQ](https://huggingface.co/Qwen/Qwen3-8B-AWQ) (all Apache-2.0) on 64 arithmetic word problems and 32 short free-text requests. On the sample, on one L4 with vLLM 0.35, FP8 at load kept 98% of the BF16 final answers with 2.7 times the KV cache and 1.7 times the output tokens per second, the AWQ checkpoint kept 97% with 3.7 times the KV cache and 2 times the throughput, and the whole comparison of four variants took 38 minutes for 1.65 tokens (EUR 1.16) of cloud compute (run of 20 December 2026). The workflow has 3 tasks. Every task runs on one managed g6.xlarge node (4 vCPU, 16 GiB, one NVIDIA L4 with 24 GB, the `node` target) that Temple Compute OS provisions for the run and removes after it; the variants share its one GPU and run in turn. To run it on your own machine, set `node` to `{kind: local}` and install the plugins with `pip install 'horus-runtime[all]'`.

## Pipeline

```
plan       check the prompts and the variants file, one file per variant          ──► plan/
measure    map: one variant per clone, load, generate greedily, read vLLM's log   ──► measured/<variant>/outputs.jsonl, stats.json, vllm.log
compare    table, bar charts, agreement with the reference variant               ──► results/comparison.csv, comparison.json, report.html, answers.jsonl
```

## Inputs / Outputs

- `prompts`: a JSONL file, one `{"id": "...", "prompt": "..."}` per line; add `"answer"` to a question with one numeric answer, and the reply's last `Answer: <number>` line is checked against it. The sample `examples/prompts.jsonl` was written for this workflow (CC0).
- `variants`: a JSON file with `reference`, optional `chat_template_kwargs` (the sample turns Qwen3's thinking off) and a `variants` list of `name`, `model`, `revision` and optional `quantization`, `kv_cache_dtype` and `safetensors_load_strategy` (`prefetch` reads the checkpoint into memory before loading; the sample sets it for the two checkpoints that fit in the node's RAM). Pre-quantized checkpoints need no `quantization`; vLLM reads it from their config.
- `results/comparison.csv` and `comparison.json`: one row per variant with weights GiB, KV cache GiB and tokens, peak GPU memory, download, load, weight-reading and generation seconds, output tokens per second, end-to-end seconds, cost, cost per million output tokens, accuracy, answer agreement, free-text similarity and identical replies; the JSON adds the GPU, driver, versions, the layer kernels and the quantization lines of each vLLM log.
- `results/report.html`: the table, the charts and the log lines.
- `results/answers.jsonl`: every prompt with each variant's reply.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `prompts` | `examples/prompts.jsonl` | Prompts (JSONL), with optional answers |
| `variants` | `examples/variants.json` | The variants and the reference |
| `max_tokens` | 512 | Longest reply |
| `max_model_len` | 4096 | Prompt plus reply, in tokens; vLLM sizes its KV cache for it |
| `seed` | 0 | Seed |
| `price_per_hour` | 2.7 | Node price per hour for the cost columns (a GPU machine in Horus tokens) |

## References

- [vLLM](https://github.com/vllm-project/vllm) (Apache-2.0): [quantization](https://docs.vllm.ai/en/v0.35.0/features/quantization/), [FP8 W8A8](https://docs.vllm.ai/en/v0.35.0/features/quantization/llm_compressor/fp8/) and [online quantization](https://docs.vllm.ai/en/v0.35.0/features/quantization/online/)
- Lin et al., "AWQ: Activation-aware Weight Quantization for LLM Compression and Acceleration", [arXiv:2306.00978](https://arxiv.org/abs/2306.00978)
- [Qwen3-8B](https://huggingface.co/Qwen/Qwen3-8B), [Qwen3-8B-FP8](https://huggingface.co/Qwen/Qwen3-8B-FP8) and [Qwen3-8B-AWQ](https://huggingface.co/Qwen/Qwen3-8B-AWQ) (Apache-2.0)

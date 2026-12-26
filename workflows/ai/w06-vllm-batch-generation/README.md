# W-82 · vLLM Batch Generation

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/vllm-batch-generation-e7e0fb?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Run a JSONL of prompts through an open LLM with vLLM on a cloud GPU: classify, extract or generate with every reply in input order, valid JSON against your schema, and tokens per second for every shard.

![Domain: AI](https://img.shields.io/badge/domain-ai-blue)

## Overview

Splits the prompts into shards and runs each shard through [vLLM](https://github.com/vllm-project/vllm) 0.35 offline, loading the model once per shard and sending every prompt of the shard in one `LLM.chat` call. With the JSON output format, vLLM's structured outputs constrain every reply to the schema, and each reply is then parsed and checked against the schema; each row records its finish reason, its token counts and any error. Prompts too long to leave room for a full reply within the context length are counted with the model's chat template and set aside as failed rows, so they never stop the rest of the shard. A merge task puts the replies back in input order and writes one report with requests, failures, tokens, load and generation time, tokens per second, the KV cache size, the GPU and the driver. The sample triages 48 customer messages to a city bike-share service (sentiment, topic, urgency and a one-line summary) with [Qwen2.5-1.5B-Instruct](https://huggingface.co/Qwen/Qwen2.5-1.5B-Instruct) (Apache-2.0). On the sample, all 48 replies came back as valid JSON matching the schema at 620 to 730 output tokens per second per shard, and the report was ready about 10 minutes after launch, for 0.34 tokens (EUR 0.24) of cloud compute (run of 20 December 2026). The workflow has 3 tasks. Every task runs on one managed g6.xlarge node (4 vCPU, 16 GiB, one NVIDIA L4 with 24 GB, the `node` target) that Temple Compute OS provisions for the run and removes after it; the shards share its one GPU and run in turn. To run it on your own machine, set `node` to `{kind: local}` and install the plugins with `pip install 'horus-runtime[all]'`.

## Pipeline

```
split      check every JSONL row, add the system prompt, write the shards       ──► shards/
generate   map: one vLLM process per shard, LLM.chat, optional JSON schema      ──► generated/<shard>/outputs.jsonl, stats.json
merge      replies in input order, stats per shard, report                      ──► results/outputs.jsonl, stats.json, report.html
```

## Inputs / Outputs

- `prompts`: a JSONL file, one row per prompt, each with a unique `id`:
  - `{"id": "...", "prompt": "..."}` for one user turn
  - `{"id": "...", "messages": [{"role": "user", "content": "..."}]}` for a chat that ends with a user turn (a leading `system` message replaces the system prompt)

  The sample `examples/prompts.jsonl` is 48 short customer messages written for this workflow (CC0).
- `schema`: the JSON schema every reply follows with the `json` output format; the sample `examples/schema.json` asks for `sentiment`, `topic`, `urgency` and `summary`.
- `results/outputs.jsonl`: one row per prompt in input order with `id`, `output`, `finish_reason`, `prompt_tokens`, `output_tokens`, the parsed `json` and an `error` for a prompt too long for the context, a reply cut at the token limit, a reply that is not JSON or one that does not match the schema.
- `results/stats.json`: totals and each shard's requests, failures, prompts too long, tokens, load and generation seconds, tokens per second, KV cache size, versions and GPU.
- `results/report.html`: the totals, a table per shard and the first replies.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `prompts` | `examples/prompts.jsonl` | Prompts (JSONL) |
| `system_prompt` | the bike-share triage instructions | Put in front of every chat without a system message; empty for none |
| `output_format` | `json` | `json` (follows the schema) or `text` |
| `schema` | `examples/schema.json` | JSON schema for the `json` format |
| `model_name` | `Qwen/Qwen2.5-1.5B-Instruct` | Any instruct model with a chat template that vLLM supports and the GPU holds |
| `num_shards` | 2 | Map clones; each loads the model once |
| `max_tokens` | 256 | Longest reply; a reply cut here is reported as failed |
| `temperature` | 0 | 0 is greedy decoding |
| `max_model_len` | 4096 | Prompt plus reply, in tokens; a prompt that leaves less than `max_tokens` is reported as too long |
| `seed` | 0 | Sampling seed |

## References

- Kwon et al., "Efficient Memory Management for Large Language Model Serving with PagedAttention", [arXiv:2309.06180](https://arxiv.org/abs/2309.06180)
- [vLLM](https://github.com/vllm-project/vllm) (Apache-2.0): [offline inference](https://docs.vllm.ai/en/v0.35.0/serving/offline_inference/) and [structured outputs](https://docs.vllm.ai/en/v0.35.0/features/structured_outputs/)
- [Qwen2.5-1.5B-Instruct](https://huggingface.co/Qwen/Qwen2.5-1.5B-Instruct) (Apache-2.0)

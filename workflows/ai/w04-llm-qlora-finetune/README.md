# W-73 · Fine-tune an LLM on Your Own Data with QLoRA

[![Run on Horus](https://img.shields.io/badge/Run%20on-Horus-4B32C3)](https://os.templecompute.com/library/fine-tune-an-llm-on-your-own-data-with-qlora-c77e69?utm_source=github&utm_medium=readme&utm_campaign=run-badge)

Fine-tune an open LLM on your own JSONL data with QLoRA on a cloud GPU, compare it with the base model on held-out examples, and download the LoRA adapter.

![Domain: AI](https://img.shields.io/badge/domain-ai-blue)

## Overview

Loads [Qwen2.5-0.5B-Instruct](https://huggingface.co/Qwen/Qwen2.5-0.5B-Instruct) (Apache-2.0) in 4-bit NF4 with bitsandbytes and trains a LoRA adapter on every linear layer with PEFT and the Hugging Face Trainer, with the loss on the assistant replies only. The same held-out examples then go to the base model and to the fine-tuned model, with the same prompts and greedy decoding, and one report puts the scores and the replies side by side. The sample data teaches the model to answer a question about a database with one SQL query, so the first run needs no setup. With the default settings on the sample, fine-tuning raised exact match on 100 held-out questions from 9% to 26% and token F1 from 0.44 to 0.77; the report was ready about 10 minutes after launch, for 0.63 tokens (EUR 0.44) of cloud compute (run of 12 December 2026). The workflow has 4 tasks. Every task runs on one managed g6.xlarge node (4 vCPU, 16 GiB, one NVIDIA L4 with 24 GB, the `node` target) that Temple Compute OS provisions for the run and removes after it. To run it on your own machine, set `node` to `{kind: local}` and install the plugins with `pip install 'horus-runtime[all]'`.

## Pipeline

```
prepare    check every JSONL row, convert it to a chat, split off the held-out set ──► data/train.jsonl, eval.jsonl
train      4-bit NF4 base + LoRA on every linear layer, loss on the replies         ──► adapter/, logs/train_summary.json
evaluate   base model vs fine-tuned on the held-out set, greedy decoding            ──► results/metrics.json, samples.jsonl
report     scores, loss curve, sample replies, settings and hardware                 ──► results/report.html
```

## Inputs / Outputs

- `dataset`: a JSONL file, one example per line, in any of these shapes:
  - `{"messages": [{"role": "user", "content": "..."}, {"role": "assistant", "content": "..."}]}` (a `system` message and earlier turns are kept; the last assistant reply is what the model learns)
  - `{"prompt": "...", "completion": "..."}`
  - `{"instruction": "...", "input": "...", "output": "..."}`

  The sample `examples/text_to_sql.jsonl` is 1,200 rows of [gretelai/synthetic_text_to_sql](https://huggingface.co/datasets/gretelai/synthetic_text_to_sql) (Apache-2.0): a table schema and a question in, one SQL query out.
- `adapter/`: the LoRA adapter (`adapter_model.safetensors`, `adapter_config.json`) with the tokenizer. Load it on the base model with `PeftModel.from_pretrained`, or merge it into the weights with `merge_and_unload()`.
- `results/metrics.json`: base and fine-tuned exact match (ignoring case, spacing, a code fence and a trailing semicolon), token F1, held-out loss and perplexity.
- `results/samples.jsonl`: every held-out prompt with the reference, the base reply and the fine-tuned reply.
- `results/report.html`: the scores, the training loss curve, five replies side by side, and the run's settings, hardware and timings.

## Parameters

| id | Default | Meaning |
|---|---|---|
| `dataset` | `examples/text_to_sql.jsonl` | Training data (JSONL) |
| `model_name` | `Qwen/Qwen2.5-0.5B-Instruct` | Any Hugging Face causal LM with a chat template, e.g. `Qwen/Qwen2.5-1.5B-Instruct` |
| `eval_size` | 100 | Rows held out for the base vs fine-tuned comparison |
| `epochs` | 2 | Passes over the training rows |
| `learning_rate` | 2e-4 | Peak learning rate (cosine decay, 5% warmup) |
| `batch_size` | 16 | Examples per optimizer step |
| `lora_r` | 16 | LoRA rank; alpha is twice the rank |
| `max_length` | 512 | Prompt plus reply, in tokens |
| `max_new_tokens` | 256 | Longest generated reply in the evaluation |
| `seed` | 42 | Held-out split, LoRA initialisation and shuffling |

## References

- Dettmers et al., "QLoRA: Efficient Finetuning of Quantized LLMs", [arXiv:2305.14314](https://arxiv.org/abs/2305.14314)
- Hu et al., "LoRA: Low-Rank Adaptation of Large Language Models", [arXiv:2106.09685](https://arxiv.org/abs/2106.09685)
- [PEFT](https://github.com/huggingface/peft), [bitsandbytes](https://github.com/bitsandbytes-foundation/bitsandbytes) and [Transformers](https://github.com/huggingface/transformers)
- [Qwen2.5-0.5B-Instruct](https://huggingface.co/Qwen/Qwen2.5-0.5B-Instruct) (Apache-2.0)
- [gretelai/synthetic_text_to_sql](https://huggingface.co/datasets/gretelai/synthetic_text_to_sql) (Apache-2.0)

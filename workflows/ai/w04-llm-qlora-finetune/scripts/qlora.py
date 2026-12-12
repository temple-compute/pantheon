#!/usr/bin/env python3
"""
QLoRA fine-tuning and evaluation of a causal language model.

train: loads the base model in 4-bit NF4 (bitsandbytes) and trains a LoRA
adapter on every linear layer with the Hugging Face Trainer. The loss covers
the assistant reply only, not the prompt. Without a GPU it trains plain LoRA
on the full-precision model instead, so the script also runs on a CPU machine.

evaluate: scores the base model and the base model plus the adapter on the
held-out chats with the same prompts and greedy decoding: loss and
perplexity of the reference reply, exact match and token F1 of the
generated reply.

Usage:
    qlora.py train --train train.jsonl --model_name Qwen/Qwen2.5-0.5B-Instruct \
        --epochs 2 --learning_rate 2e-4 --batch_size 16 --lora_r 16 --max_length 512 \
        --seed 42 --out_adapter adapter --out_summary train_summary.json
    qlora.py evaluate --adapter adapter --eval eval.jsonl --max_length 512 \
        --max_new_tokens 256 --out_metrics metrics.json --out_samples samples.jsonl
    qlora.py --selftest
"""

import argparse
import contextlib
import json
import math
import platform
import re
import sys
import time
from collections import Counter
from pathlib import Path


def normalize(text: str) -> str:
    """Compare replies without case, spacing, a markdown code fence or a trailing semicolon."""
    text = re.sub(r"^```[\w-]*\s*|\s*```$", "", text.strip())
    return " ".join(text.lower().split()).rstrip(";").strip()


def token_f1(pred: str, ref: str) -> float:
    p, r = normalize(pred).split(), normalize(ref).split()
    common = sum((Counter(p) & Counter(r)).values())
    if not common:
        return float(p == r)
    precision, recall = common / len(p), common / len(r)
    return 2 * precision * recall / (precision + recall)


def selftest() -> None:
    assert normalize("```sql\nSELECT  *\nFROM t;\n```") == "select * from t"
    assert normalize("SELECT * FROM t") == normalize("select *  from t;")
    assert token_f1("select a from t", "SELECT a FROM t;") == 1.0
    assert token_f1("", "") == 1.0 and token_f1("x", "y") == 0.0
    assert abs(token_f1("select a from t", "select b from t") - 0.75) < 1e-9


def read_chats(path: str) -> list[list[dict]]:
    with open(path, encoding="utf-8") as f:
        return [json.loads(line)["messages"] for line in f if line.strip()]


def load(model_name: str, tokenizer_from: str | None = None):
    """The base model: 4-bit NF4 on a GPU, full precision on a CPU."""
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer, BitsAndBytesConfig

    gpu = torch.cuda.is_available()
    quant = (
        BitsAndBytesConfig(
            load_in_4bit=True,
            bnb_4bit_quant_type="nf4",
            bnb_4bit_use_double_quant=True,
            bnb_4bit_compute_dtype=torch.bfloat16,
        )
        if gpu
        else None
    )
    model = AutoModelForCausalLM.from_pretrained(
        model_name,
        quantization_config=quant,
        dtype=torch.bfloat16 if gpu else torch.float32,
        device_map={"": 0} if gpu else None,
    )
    tok = AutoTokenizer.from_pretrained(tokenizer_from or model_name)
    if tok.pad_token is None:
        tok.pad_token = tok.eos_token
    return model, tok, gpu


def prompt_ids(tok, chat: list[dict]) -> list[int]:
    text = tok.apply_chat_template(chat[:-1], tokenize=False, add_generation_prompt=True)
    return tok(text, add_special_tokens=False)["input_ids"]


def encode(tok, chat: list[dict], max_length: int) -> dict | None:
    """Prompt + reply + end-of-turn, with the loss on the reply only. None if the prompt fills max_length."""
    prompt = prompt_ids(tok, chat)
    if len(prompt) >= max_length:
        return None
    reply = tok(chat[-1]["content"], add_special_tokens=False)["input_ids"] + [tok.eos_token_id]
    ids = (prompt + reply)[:max_length]
    labels = ([-100] * len(prompt) + reply)[:max_length]
    return {"input_ids": ids, "attention_mask": [1] * len(ids), "labels": labels}


def hardware() -> dict:
    import bitsandbytes
    import peft
    import torch
    import transformers

    info = {
        "python": platform.python_version(),
        "torch": torch.__version__,
        "cuda": torch.version.cuda,
        "transformers": transformers.__version__,
        "peft": peft.__version__,
        "bitsandbytes": bitsandbytes.__version__,
    }
    if torch.cuda.is_available():
        info["device"] = torch.cuda.get_device_name(0)
        info["gpu_memory_gb"] = round(torch.cuda.get_device_properties(0).total_memory / 2**30, 1)
    else:
        info["device"] = f"CPU ({platform.machine()})"
    return info


def train(args: argparse.Namespace) -> None:
    import torch
    from peft import LoraConfig, get_peft_model, prepare_model_for_kbit_training
    from transformers import DataCollatorForSeq2Seq, Trainer, TrainingArguments, set_seed

    set_seed(args.seed)
    t0 = time.time()
    model, tok, gpu = load(args.model_name)
    tok.padding_side = "right"
    rows = [e for e in (encode(tok, c, args.max_length) for c in read_chats(args.train)) if e]
    if not rows:
        sys.exit(f"every prompt is longer than max_length={args.max_length} tokens")
    if gpu:
        model = prepare_model_for_kbit_training(model)
    lora = LoraConfig(
        r=args.lora_r,
        lora_alpha=2 * args.lora_r,
        lora_dropout=0.05,
        target_modules="all-linear",
        task_type="CAUSAL_LM",
    )
    model = get_peft_model(model, lora)
    trainable, total = model.get_nb_trainable_parameters()

    trainer = Trainer(
        model=model,
        args=TrainingArguments(
            output_dir="trainer_tmp",
            num_train_epochs=args.epochs,
            learning_rate=args.learning_rate,
            per_device_train_batch_size=args.batch_size,
            lr_scheduler_type="cosine",
            warmup_steps=0.05,  # <1 is a fraction of total steps (transformers 5)
            logging_steps=5,
            save_strategy="no",
            report_to="none",
            bf16=gpu,
            seed=args.seed,
        ),
        train_dataset=rows,
        data_collator=DataCollatorForSeq2Seq(tok, padding=True, label_pad_token_id=-100),
    )
    t_train = time.time()
    result = trainer.train()
    train_seconds = time.time() - t_train

    model.save_pretrained(args.out_adapter)
    tok.save_pretrained(args.out_adapter)
    summary = {
        "model_name": args.model_name,
        "method": "QLoRA (4-bit NF4 base)" if gpu else "LoRA (full-precision base, no GPU)",
        "train_examples": len(rows),
        "skipped_examples": len(read_chats(args.train)) - len(rows),
        "hyperparameters": {
            "epochs": args.epochs,
            "learning_rate": args.learning_rate,
            "batch_size": args.batch_size,
            "lora_r": args.lora_r,
            "lora_alpha": 2 * args.lora_r,
            "lora_dropout": 0.05,
            "max_length": args.max_length,
            "seed": args.seed,
        },
        "trainable_parameters": trainable,
        "total_parameters": total,
        "steps": result.global_step,
        "final_train_loss": result.training_loss,
        "train_seconds": round(train_seconds, 1),
        "total_seconds": round(time.time() - t0, 1),
        "peak_gpu_memory_gb": round(torch.cuda.max_memory_allocated() / 2**30, 2) if gpu else None,
        "hardware": hardware(),
        "loss_history": [
            {"step": h["step"], "loss": h["loss"]} for h in trainer.state.log_history if "loss" in h
        ],
    }
    Path(args.out_summary).write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: v for k, v in summary.items() if k != "loss_history"}, indent=1))


def evaluate(args: argparse.Namespace) -> None:
    import torch
    from peft import PeftModel
    from transformers import DataCollatorForSeq2Seq

    t0 = time.time()
    base_name = json.loads((Path(args.adapter) / "adapter_config.json").read_text())["base_model_name_or_path"]
    model, tok, gpu = load(base_name, tokenizer_from=args.adapter)
    model = PeftModel.from_pretrained(model, args.adapter).eval()
    device = model.device
    chats = read_chats(args.eval)
    encoded = [e for e in (encode(tok, c, args.max_length) for c in chats) if e]
    collate = DataCollatorForSeq2Seq(tok, padding=True, label_pad_token_id=-100)
    bs = args.batch_size

    @torch.no_grad()
    def mean_loss() -> float:
        tok.padding_side = "right"
        total, count = 0.0, 0
        for i in range(0, len(encoded), bs):
            batch = {k: v.to(device) for k, v in collate(encoded[i : i + bs]).items()}
            n = int((batch["labels"][:, 1:] != -100).sum())
            total += model(**batch).loss.item() * n
            count += n
        return total / count

    @torch.no_grad()
    def generate() -> list[str]:
        tok.padding_side = "left"
        out = []
        for i in range(0, len(chats), bs):
            texts = [tok.apply_chat_template(c[:-1], tokenize=False, add_generation_prompt=True) for c in chats[i : i + bs]]
            enc = tok(texts, return_tensors="pt", padding=True, add_special_tokens=False).to(device)
            gen = model.generate(
                **enc,
                max_new_tokens=args.max_new_tokens,
                do_sample=False,
                temperature=None,
                top_p=None,
                top_k=None,
                pad_token_id=tok.pad_token_id,
            )
            out += tok.batch_decode(gen[:, enc["input_ids"].shape[1] :], skip_special_tokens=True)
        return [o.strip() for o in out]

    refs = [c[-1]["content"] for c in chats]
    metrics, replies = {}, {}
    for label, ctx in (("base", model.disable_adapter()), ("fine_tuned", contextlib.nullcontext())):
        with ctx:
            loss = mean_loss()
            replies[label] = generate()
        metrics[label] = {
            "loss": round(loss, 4),
            "perplexity": round(math.exp(loss), 3),
            "exact_match": round(sum(normalize(p) == normalize(r) for p, r in zip(replies[label], refs)) / len(refs), 4),
            "token_f1": round(sum(token_f1(p, r) for p, r in zip(replies[label], refs)) / len(refs), 4),
        }
        print(label, metrics[label])

    Path(args.out_metrics).write_text(
        json.dumps(
            {
                "base_model": base_name,
                "eval_examples": len(chats),
                "max_new_tokens": args.max_new_tokens,
                **metrics,
                "seconds": round(time.time() - t0, 1),
                "hardware": hardware(),
            },
            indent=1,
        )
    )
    with open(args.out_samples, "w", encoding="utf-8") as f:
        for chat, ref, b, ft in zip(chats, refs, replies["base"], replies["fine_tuned"]):
            row = {
                "prompt": chat[-2]["content"],
                "reference": ref,
                "base": b,
                "fine_tuned": ft,
                "base_match": normalize(b) == normalize(ref),
                "fine_tuned_match": normalize(ft) == normalize(ref),
            }
            f.write(json.dumps(row, ensure_ascii=False) + "\n")


def main() -> None:
    if "--selftest" in sys.argv:
        selftest()
        return
    to_int = lambda v: int(float(v))  # noqa: E731 - number inputs may arrive as "16.0"
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("train")
    t.add_argument("--train", required=True)
    t.add_argument("--model_name", required=True)
    t.add_argument("--epochs", type=float, required=True)
    t.add_argument("--learning_rate", type=float, required=True)
    t.add_argument("--batch_size", type=to_int, required=True)
    t.add_argument("--lora_r", type=to_int, required=True)
    t.add_argument("--max_length", type=to_int, required=True)
    t.add_argument("--seed", type=to_int, default=42)
    t.add_argument("--out_adapter", required=True)
    t.add_argument("--out_summary", required=True)
    e = sub.add_parser("evaluate")
    e.add_argument("--adapter", required=True)
    e.add_argument("--eval", required=True)
    e.add_argument("--max_length", type=to_int, required=True)
    e.add_argument("--max_new_tokens", type=to_int, required=True)
    e.add_argument("--batch_size", type=to_int, default=16)
    e.add_argument("--out_metrics", required=True)
    e.add_argument("--out_samples", required=True)
    args = ap.parse_args()
    (train if args.cmd == "train" else evaluate)(args)


if __name__ == "__main__":
    main()

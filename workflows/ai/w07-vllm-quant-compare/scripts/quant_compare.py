#!/usr/bin/env python3
"""
Compare quantized variants of one model with vLLM on the same prompts, for a Horus map.

    plan     check the prompts and the variants file, write one file per variant (stdlib)
    measure  one variant: download, load, generate every prompt greedily, read vLLM's log
    compare  table, plot and agreement with the reference variant's outputs (stdlib)

Prompts JSONL: {"id": "...", "prompt": "..."} per line, with an optional
"answer" for a question that has one checkable answer. The reply's last
"Answer: <number>" line is compared with it.

Variants JSON:
    {"reference": "bf16", "chat_template_kwargs": {...},
     "variants": [{"name": "bf16", "model": "org/repo", "revision": "...",
                   "quantization": null, "kv_cache_dtype": "auto",
                   "safetensors_load_strategy": null}, ...]}

Usage:
    quant_compare.py plan --variants v.json --prompts p.jsonl --out variants/
    quant_compare.py measure --variant variants/00_bf16.json --prompts p.jsonl ... --out out/
    quant_compare.py compare --variants variants/ --results measured/ --prompts p.jsonl ...
    quant_compare.py selftest
"""

import argparse
import csv
import difflib
import html
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,39}$")
ANSWER = re.compile(r"answer\s*[:=]\s*\**\s*\$?\s*(-?[\d,]*\.?\d+)", re.IGNORECASE)
VARIANT_KEYS = {"name", "model", "revision", "quantization", "kv_cache_dtype", "safetensors_load_strategy"}


def param(value: str) -> str:
    """A number or string parameter: the value itself or the file holding it."""
    try:
        is_file = Path(value).is_file()
    except OSError:  # a long literal value is not a valid file name
        is_file = False
    raw = Path(value).read_text().strip() if is_file else value
    try:
        parsed = json.loads(raw)
        return parsed if isinstance(parsed, str) else raw
    except json.JSONDecodeError:
        return raw


def number(value: str) -> float:
    return float(param(value))


def read_prompts(path: str) -> list[dict]:
    rows, errors = [], []
    for n, line in enumerate(Path(path).read_text().splitlines(), 1):
        if not line.strip():
            continue
        try:
            row = json.loads(line)
            if not isinstance(row, dict) or not isinstance(row.get("prompt"), str) or not row["prompt"].strip():
                raise ValueError('expected an object with a "prompt" string')
            rows.append({"id": str(row.get("id", n)), "prompt": row["prompt"], "answer": row.get("answer")})
        except (json.JSONDecodeError, ValueError) as e:
            errors.append(f"line {n}: {e}")
    if errors:
        sys.exit("prompts file has bad lines:\n" + "\n".join(errors[:20]))
    if not rows:
        sys.exit("prompts file is empty")
    if len({r["id"] for r in rows}) != len(rows):
        sys.exit("prompt ids must be unique")
    return rows


# ---------------------------------------------------------------- plan


def plan(variants_path: str, prompts: str, out: str) -> list[dict]:
    rows = read_prompts(prompts)
    doc = json.loads(Path(variants_path).read_text())
    variants = doc.get("variants") if isinstance(doc, dict) else None
    if not isinstance(variants, list) or not variants:
        sys.exit('variants file needs a non-empty "variants" list')
    for v in variants:
        if not isinstance(v, dict) or not isinstance(v.get("model"), str) or not NAME.match(str(v.get("name", ""))):
            sys.exit(f"each variant needs a model and a short name (letters, digits, . _ -): {v}")
        if set(v) - VARIANT_KEYS:
            sys.exit(f"unknown keys in variant {v['name']}: {sorted(set(v) - VARIANT_KEYS)}")
    names = [v["name"] for v in variants]
    if len(set(names)) != len(names):
        sys.exit("variant names must be unique")
    ref = doc.get("reference") or names[0]
    if ref not in names:
        sys.exit(f"reference {ref!r} is not one of the variants {names}")
    kwargs = doc.get("chat_template_kwargs") or {}
    Path(out).mkdir(parents=True, exist_ok=True)
    plans = []
    for i, v in enumerate(variants):
        later = {(w["model"], w.get("revision")) for w in variants[i + 1 :]}
        p = {
            **v,
            "index": i,
            "reference": v["name"] == ref,
            "chat_template_kwargs": kwargs,
            # Free the node's disk unless a later variant loads the same weights.
            "keep_weights": (v["model"], v.get("revision")) in later,
        }
        (Path(out) / f"{i:02d}_{v['name']}.json").write_text(json.dumps(p, indent=2))
        plans.append(p)
    checkable = sum(r["answer"] is not None for r in rows)
    print(f"{len(rows)} prompts ({checkable} with an answer), {len(plans)} variants, reference {ref}")
    return plans


# ---------------------------------------------------------------- measure

# Each key takes the first pattern that matches, the last hit of it in the log.
LOG_PATTERNS = {
    "weights_gib": r"Model loading took ([\d.]+) GiB memory",
    # The cache after warm-up; "Available KV cache memory" is the estimate before it.
    "kv_cache_gib": (r"Extended KV cache to \d+ blocks \(([\d.]+) GiB\)", r"Available KV cache memory: ([\d.]+) GiB"),
    "kv_cache_tokens": r"KV cache size: ([\d,]+) tokens",
    "max_concurrency": r"Maximum concurrency for [\d,]+ tokens per request: ([\d.]+)x",
    "loading_weights_s": r"Loading weights took ([\d.]+) seconds",
}
# Log lines worth keeping as they are: quantization, kernels, fallbacks.
LOG_KEEP = re.compile(r"quantiz|fp8|marlin|awq|gptq|kernel|fall(ing)? ?back|W8A16|W4A16", re.IGNORECASE)


def parse_log(text: str) -> dict:
    found = {}
    for key, pats in LOG_PATTERNS.items():
        for pat in (pats,) if isinstance(pats, str) else pats:
            hits = re.findall(pat, text)
            if hits:
                found[key] = float(hits[-1].replace(",", ""))
                break
    if "kv_cache_tokens" in found:
        found["kv_cache_tokens"] = int(found["kv_cache_tokens"])
    keep = []
    for line in text.splitlines():
        line = re.sub(r"^.*?\] ", "", line.strip())  # drop the process and time prefix
        if LOG_KEEP.search(line) and line not in keep and len(keep) < 40:
            keep.append(line[:300])
    found["log_lines"] = keep
    return found


class GpuPeak(threading.Thread):
    """Polls nvidia-smi for the highest memory.used while the variant runs."""

    def __init__(self):
        super().__init__(daemon=True)
        self.peak_mib, self.total_mib, self.stop = 0, None, threading.Event()

    def run(self):
        while not self.stop.is_set():
            try:
                q = subprocess.run(
                    ["nvidia-smi", "--query-gpu=memory.used,memory.total", "--format=csv,noheader,nounits"],
                    capture_output=True,
                    text=True,
                    check=True,
                ).stdout.splitlines()[0]
                used, total = (int(x) for x in q.split(","))
                self.peak_mib, self.total_mib = max(self.peak_mib, used), total
            except (OSError, subprocess.CalledProcessError, ValueError, IndexError):
                return
            self.stop.wait(0.5)


def gpu_info() -> dict:
    try:
        q = subprocess.run(
            ["nvidia-smi", "--query-gpu=name,driver_version,compute_cap", "--format=csv,noheader"],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        name, driver, cap = [x.strip() for x in q.splitlines()[0].split(",")]
        return {"gpu": name, "driver": driver, "compute_capability": cap}
    except (OSError, subprocess.CalledProcessError, ValueError):
        return {"gpu": "none", "driver": None, "compute_capability": None}


def measure(a: argparse.Namespace) -> None:
    """Runs the variant in a child process to keep vLLM's whole log (engine included)."""
    t0 = time.time()
    v = json.loads(Path(a.variant).read_text())
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    print(f"variant {v['name']}: {v['model']} quantization={v.get('quantization')}", flush=True)
    peak = GpuPeak()
    peak.start()
    cmd = [sys.executable, __file__, "run", "--variant", a.variant, "--prompts", a.prompts]
    cmd += ["--max_tokens", a.max_tokens, "--max_model_len", a.max_model_len, "--seed", a.seed, "--out", a.out]
    env = {**os.environ, "VLLM_ALLOW_INSECURE_SERIALIZATION": "1"}  # apply_model sends our own function
    log = []
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env) as p:
        for line in p.stdout:
            print(line, end="", flush=True)  # unbuffered, so the run's log follows live
            log.append(line)
    peak.stop.set()
    peak.join(2)
    text = "".join(log)
    # Keep the head and tail only: start-up and the summary lines are there.
    (out / "vllm.log").write_text(text if len(text) < 200_000 else text[:150_000] + "\n...\n" + text[-50_000:])
    if not v.get("keep_weights"):
        drop_weights(v["model"])
    if p.returncode:
        sys.exit(f"variant {v['name']} failed with exit code {p.returncode}; see vllm.log")
    stats = json.loads((out / "run.json").read_text())
    wall = time.time() - t0
    price = number(a.price_per_hour)
    stats.update(parse_log(text))
    stats.update(
        {
            "peak_gpu_memory_gib": round(peak.peak_mib / 1024, 2) if peak.peak_mib else None,
            "gpu_memory_total_gib": round(peak.total_mib / 1024, 2) if peak.total_mib else None,
            "wall_seconds": round(wall, 1),
            "price_per_hour": price,
            "cost": round(wall / 3600 * price, 4),
            "cost_per_million_output_tokens": (
                round(price / (stats["output_tokens_per_s"] * 3600) * 1e6, 3) if stats["output_tokens_per_s"] else None
            ),
        }
    )
    (out / "stats.json").write_text(json.dumps(stats, indent=2))
    print(json.dumps({k: x for k, x in stats.items() if k != "log_lines"}, indent=2))


def drop_weights(model: str) -> None:
    try:
        from huggingface_hub.constants import HF_HUB_CACHE
    except ImportError:
        return
    path = Path(HF_HUB_CACHE) / ("models--" + model.replace("/", "--"))
    if path.is_dir():
        shutil.rmtree(path, ignore_errors=True)
        print(f"removed {path} to free disk", flush=True)


def kernels(model) -> dict:
    """Quantization method and kernel classes per linear layer, counted (runs inside the worker)."""
    seen: dict[str, int] = {}
    for mod in model.modules():
        qm = getattr(mod, "quant_method", None)
        if qm is None or type(qm).__name__ == "UnquantizedEmbeddingMethod":
            continue
        ks = {type(x).__name__ for obj in (qm, mod) for x in vars(obj).values() if type(x).__name__.endswith("Kernel")}
        ks |= {x.__name__ for obj in (qm, mod) for x in vars(obj).values() if isinstance(x, type)}
        key = " + ".join([type(qm).__name__, *sorted(ks)])
        seen[key] = seen.get(key, 0) + 1
    return seen


def run(a: argparse.Namespace) -> None:
    v = json.loads(Path(a.variant).read_text())
    rows = read_prompts(a.prompts)
    info = gpu_info()
    print(f"GPU {info['gpu']} (SM {info['compute_capability']}), driver {info['driver']}", flush=True)
    from huggingface_hub import snapshot_download

    t = time.time()
    snapshot_download(v["model"], revision=v.get("revision"), ignore_patterns=["*.bin", "*.pt", "*.pth", "*.gguf"])
    download_s = time.time() - t

    import torch
    import vllm
    from vllm import LLM, SamplingParams

    seed, max_tokens, max_model_len = int(number(a.seed)), int(number(a.max_tokens)), int(number(a.max_model_len))
    t = time.time()
    llm = LLM(
        model=v["model"],
        revision=v.get("revision"),
        quantization=v.get("quantization"),
        kv_cache_dtype=v.get("kv_cache_dtype") or "auto",
        # "prefetch" reads the files into the page cache first: faster on network disks (cloud volumes).
        safetensors_load_strategy=v.get("safetensors_load_strategy"),
        max_model_len=max_model_len,
        seed=seed,
    )
    load_s = time.time() - t
    try:
        used = llm.apply_model(kernels)[0]
    except Exception as e:  # informative only; never fail the variant on it
        used = {"error": str(e)[:200]}
    print("layers:", json.dumps(used), flush=True)

    # Greedy and fixed: differences between variants then come from the weights, not sampling.
    params = SamplingParams(temperature=0.0, top_p=1.0, max_tokens=max_tokens, seed=seed)
    msgs = [[{"role": "user", "content": r["prompt"]}] for r in rows]
    t = time.time()
    outs = llm.chat(msgs, params, use_tqdm=False, chat_template_kwargs=v.get("chat_template_kwargs") or None)
    gen_s = time.time() - t
    out = Path(a.out)
    prompt_tok = out_tok = cut = 0
    with open(out / "outputs.jsonl", "w") as f:
        for r, o in zip(rows, outs, strict=True):
            c = o.outputs[0]
            prompt_tok += len(o.prompt_token_ids)
            out_tok += len(c.token_ids)
            cut += c.finish_reason == "length"
            rec = {"id": r["id"], "output": c.text, "finish_reason": c.finish_reason, "output_tokens": len(c.token_ids)}
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    stats = {
        "name": v["name"],
        "index": v["index"],
        "reference": v["reference"],
        "model": v["model"],
        "revision": v.get("revision"),
        "quantization": v.get("quantization") or llm.llm_engine.vllm_config.model_config.quantization,
        "kv_cache_dtype": v.get("kv_cache_dtype") or "auto",
        "safetensors_load_strategy": v.get("safetensors_load_strategy"),
        "requests": len(rows),
        "cut_at_max_tokens": cut,
        "prompt_tokens": prompt_tok,
        "output_tokens": out_tok,
        "download_seconds": round(download_s, 1),
        "load_seconds": round(load_s, 1),
        "generate_seconds": round(gen_s, 2),
        "output_tokens_per_s": round(out_tok / gen_s, 1) if gen_s else None,
        "requests_per_s": round(len(rows) / gen_s, 2) if gen_s else None,
        "layers": used,
        "settings": {"max_tokens": max_tokens, "max_model_len": max_model_len, "seed": seed, "temperature": 0},
        "versions": {"vllm": vllm.__version__, "torch": torch.__version__, "cuda": torch.version.cuda},
        **info,
    }
    (out / "run.json").write_text(json.dumps(stats, indent=2))


# ---------------------------------------------------------------- compare


def final_answer(text: str) -> str | None:
    hits = ANSWER.findall(text or "")
    if not hits:
        return None
    raw = hits[-1].replace(",", "")
    try:
        x = float(raw)
    except ValueError:
        return None
    return str(int(x)) if x == int(x) else str(x)


def similarity(a: str, b: str) -> float:
    """Word-level difflib ratio: 1.0 for identical text, 0 for nothing in common."""
    return difflib.SequenceMatcher(None, a.split(), b.split(), autojunk=False).ratio()


def agreement(rows: list[dict], ref: dict[str, str], other: dict[str, str]) -> dict:
    checkable = [r for r in rows if r["answer"] is not None]
    free = [r for r in rows if r["answer"] is None]
    ans_ref = {r["id"]: final_answer(ref.get(r["id"], "")) for r in checkable}
    ans = {r["id"]: final_answer(other.get(r["id"], "")) for r in checkable}
    gold = {r["id"]: final_answer(f"Answer: {r['answer']}") for r in checkable}
    n = len(checkable)
    sims = [similarity(ref.get(r["id"], ""), other.get(r["id"], "")) for r in free]
    return {
        "answers_checked": n,
        "answer_agreement": round(sum(a is not None and ans[i] == a for i, a in ans_ref.items()) / n, 3) if n else None,
        "accuracy": round(sum(ans[i] is not None and ans[i] == gold[i] for i in ans) / n, 3) if n else None,
        "free_text_checked": len(free),
        "free_text_similarity": round(sum(sims) / len(sims), 3) if sims else None,
        "identical_outputs": round(
            sum(ref.get(r["id"]) is not None and ref.get(r["id"]) == other.get(r["id"]) for r in rows) / len(rows), 3
        ),
    }


COLUMNS = [
    ("name", "variant"),
    ("model", "model"),
    ("quantization", "quantization"),
    ("weights_gib", "weights GiB"),
    ("kv_cache_gib", "KV cache GiB"),
    ("kv_cache_tokens", "KV cache tokens"),
    ("peak_gpu_memory_gib", "peak GPU GiB"),
    ("download_seconds", "download s"),
    ("load_seconds", "load s"),
    ("loading_weights_s", "reading weights s"),
    ("generate_seconds", "generate s"),
    ("output_tokens_per_s", "output tok/s"),
    ("wall_seconds", "end to end s"),
    ("cost", "cost"),
    ("cost_per_million_output_tokens", "cost per 1M output tok"),
    ("accuracy", "accuracy"),
    ("answer_agreement", "answer agreement"),
    ("free_text_similarity", "free-text similarity"),
    ("identical_outputs", "identical outputs"),
]


def compare(a: argparse.Namespace) -> dict:
    rows = read_prompts(a.prompts)
    planned = [json.loads(p.read_text()) for p in sorted(Path(a.variants).glob("*.json"))]
    measured = {}
    for d in Path(a.results).iterdir():
        if (d / "stats.json").is_file():
            s = json.loads((d / "stats.json").read_text())
            outs = [json.loads(x) for x in (d / "outputs.jsonl").read_text().splitlines() if x.strip()]
            measured[s["name"]] = (s, {o["id"]: o["output"] for o in outs})
    ref_name = next(p["name"] for p in planned if p["reference"])
    missing = [p["name"] for p in planned if p["name"] not in measured]
    table = []
    for p in planned:
        if p["name"] not in measured:
            continue
        s, outs = measured[p["name"]]
        agree = agreement(rows, measured[ref_name][1], outs) if ref_name in measured else {}
        table.append({**{k: s.get(k) for k, _ in COLUMNS if k in s}, **agree, "layers": s.get("layers")})
    first = next(iter(measured.values()), ({}, {}))[0]
    doc = {
        "reference": ref_name,
        "failed_variants": missing,
        "agreement_method": (
            "answer agreement: share of checkable prompts whose last 'Answer: <number>' equals the reference's; "
            "accuracy: share equal to the prompt's answer; free-text similarity: mean word-level difflib ratio "
            "against the reference's reply; identical outputs: share of replies equal to the reference's, character "
            "for character"
        ),
        "variants": table,
        "hardware": {k: first.get(k) for k in ("gpu", "driver", "compute_capability", "versions", "settings")},
        "log_lines": {n: s.get("log_lines", []) for n, (s, _) in measured.items()},
    }
    for path in (a.table_json, a.table_csv, a.report, a.answers):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(a.table_json).write_text(json.dumps(doc, indent=2))
    with open(a.table_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([label for _, label in COLUMNS])
        w.writerows([[t.get(k) for k, _ in COLUMNS] for t in table])
    with open(a.answers, "w") as f:
        for r in rows:
            rec = {"id": r["id"], "answer": r["answer"]}
            rec.update({n: outs.get(r["id"]) for n, (_, outs) in measured.items()})
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    Path(a.report).write_text(render(doc))
    print(json.dumps({"variants": [t["name"] for t in table], "failed": missing}, indent=2))
    if not table:
        sys.exit("no variant finished")
    return doc


def bars(title: str, items: list[tuple[str, float | None]], unit: str) -> str:
    """One horizontal bar chart as inline SVG."""
    e = html.escape
    vals = [v for _, v in items if isinstance(v, (int, float))]
    top = max(vals) if vals else 1
    h = 26
    out = [f'<svg width="520" height="{len(items) * h + 30}" role="img" aria-label="{e(title)}">']
    out.append(f'<text x="0" y="16" font-weight="600">{e(title)}</text>')
    for i, (name, v) in enumerate(items):
        y = 26 + i * h
        w = 0 if not isinstance(v, (int, float)) or not top else 300 * v / top
        out.append(f'<text x="0" y="{y + 15}">{e(name)}</text>')
        out.append(f'<rect x="110" y="{y + 3}" width="{w:.1f}" height="16" fill="#4b32c3"/>')
        out.append(f'<text x="{116 + w:.1f}" y="{y + 15}">{e(str(v))} {e(unit)}</text>')
    return "".join(out) + "</svg>"


def render(doc: dict) -> str:
    e = html.escape
    t = doc["variants"]
    head = "".join(f"<th>{e(label)}</th>" for _, label in COLUMNS)
    body = "".join("<tr>" + "".join(f"<td>{e(str(r.get(k)))}</td>" for k, _ in COLUMNS) + "</tr>" for r in t)
    charts = "".join(
        bars(title, [(r["name"], r.get(key)) for r in t], unit)
        for title, key, unit in [
            ("Generation throughput", "output_tokens_per_s", "tok/s"),
            ("Weights on the GPU", "weights_gib", "GiB"),
            ("KV cache", "kv_cache_tokens", "tokens"),
            ("Answer agreement with the reference", "answer_agreement", ""),
            ("Free-text similarity with the reference", "free_text_similarity", ""),
        ]
    )
    layers = "".join(
        f"<li><b>{e(r['name'])}</b>: {e(json.dumps(r.get('layers')))}</li>" for r in t if r.get("layers") is not None
    )
    logs = "".join(
        f"<h3>{e(n)}</h3><pre>{e(chr(10).join(lines) or 'none')}</pre>" for n, lines in doc["log_lines"].items()
    )
    hw = doc["hardware"]
    failed = ", ".join(doc["failed_variants"]) or "none"
    return f"""<!doctype html><html><head><meta charset="utf-8"><title>vLLM quantization compare</title>
<style>body{{font:14px system-ui,sans-serif;max-width:1200px;margin:2rem auto;padding:0 1rem}}
table{{border-collapse:collapse;width:100%}}td,th{{border:1px solid #ddd;padding:4px 6px;text-align:left}}
svg{{font:12px system-ui,sans-serif;margin:0 1rem 1rem 0}}pre{{white-space:pre-wrap;font-size:12px}}</style></head>
<body><h1>vLLM quantization compare</h1>
<p>Reference: <b>{e(doc["reference"])}</b>. Failed variants: {e(failed)}.
{e(str(hw.get("gpu")))} (SM {e(str(hw.get("compute_capability")))}), driver {e(str(hw.get("driver")))},
versions {e(json.dumps(hw.get("versions")))}, settings {e(json.dumps(hw.get("settings")))}.</p>
<table><tr>{head}</tr>{body}</table>
<p>{e(doc["agreement_method"])}.</p>
<div>{charts}</div>
<h2>Linear layers: quantization method and kernel</h2><ul>{layers}</ul>
<h2>Quantization lines from the vLLM log</h2>{logs}
</body></html>"""


# ---------------------------------------------------------------- selftest


def selftest() -> None:
    import tempfile

    assert final_answer("so 12 + 3 = 15.\nAnswer: 1,215") == "1215"
    assert final_answer("**Answer:** 64.0") == "64"
    assert final_answer("Answer: 3\nwait\nAnswer: 4") == "4"
    assert final_answer("no number here") is None
    assert similarity("a b c d", "a b c d") == 1.0 and similarity("a b", "c d") == 0.0
    assert parse_log(
        "INFO 12-20 [gpu_model_runner.py:1] Model loading took 15.27 GiB memory and 30.1 seconds\n"
        "INFO [x] GPU KV cache size: 36,864 tokens, Maximum concurrency for 4,096 tokens per request: 9.00x\n"
        "WARNING [y] Your GPU does not have native support for FP8 computation; using FP8 Marlin\n"
    ) == {
        "weights_gib": 15.27,
        "kv_cache_tokens": 36864,
        "max_concurrency": 9.0,
        "log_lines": ["Your GPU does not have native support for FP8 computation; using FP8 Marlin"],
    }
    # Real vLLM 0.35 lines (BF16 and fp8_per_tensor on an L4): the cache shrinks after warm-up.
    for est, final, tokens, blocks in (("5.36", "3.52", "25,600", 400), ("11.45", "9.56", "69,632", 1088)):
        log = (
            f"INFO 12-20 18:10:44 [gpu_worker.py:866] Available KV cache memory: {est} GiB\n"
            f"INFO 12-20 18:11:10 [kv_cache_utils.py:1218] GPU KV cache size: {tokens} tokens, "
            "Maximum concurrency for 4,096 tokens per request: 6.25x\n"
            f"INFO 12-20 18:11:10 [extensible_kv_cache.py:546] Extended KV cache to {blocks} blocks ({final} GiB).\n"
        )
        got = parse_log(log)
        assert got["kv_cache_gib"] == float(final) and got["kv_cache_tokens"] == int(tokens.replace(",", ""))
        assert parse_log(log.splitlines()[0])["kv_cache_gib"] == float(est)  # older vLLM: no extension line
    # A missing reply or answer on both sides is not agreement.
    none = agreement([{"id": "q", "answer": "1"}, {"id": "t", "answer": None}], {}, {"q": "no answer"})
    assert none["answer_agreement"] == 0 and none["identical_outputs"] == 0
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        prompts = [{"id": "m1", "prompt": "1+1?", "answer": "2"}, {"id": "m2", "prompt": "2+2?", "answer": 4}]
        prompts.append({"id": "t1", "prompt": "Say hi."})
        (p / "p.jsonl").write_text("\n".join(json.dumps(x) for x in prompts) + "\n")
        doc = {
            "reference": "b",
            "variants": [
                {"name": "a", "model": "m/x", "quantization": "fp8_per_tensor"},
                {"name": "b", "model": "m/x"},
                {"name": "c", "model": "m/y"},
            ],
        }
        (p / "v.json").write_text(json.dumps(doc))
        plans = plan(str(p / "v.json"), str(p / "p.jsonl"), str(p / "plan"))
        assert [x["keep_weights"] for x in plans] == [True, False, False]
        assert [x["reference"] for x in plans] == [False, True, False]
        replies = {
            "a": ["Answer: 2", "Answer: 5", "hello there"],
            "b": ["Answer: 2", "Answer: 4", "hello there"],
        }
        for name, texts in replies.items():  # c failed: no folder
            d = p / "res" / name
            d.mkdir(parents=True)
            stat = {"name": name, "output_tokens_per_s": 10.0, "layers": {}, "log_lines": [], "gpu": "L4"}
            (d / "stats.json").write_text(json.dumps(stat))
            recs = [{"id": x["id"], "output": t} for x, t in zip(prompts, texts, strict=True)]
            (d / "outputs.jsonl").write_text("\n".join(json.dumps(r) for r in recs))
        args = argparse.Namespace(
            prompts=str(p / "p.jsonl"),
            variants=str(p / "plan"),
            results=str(p / "res"),
            table_json=str(p / "o/t.json"),
            table_csv=str(p / "o/t.csv"),
            report=str(p / "o/r.html"),
            answers=str(p / "o/a.jsonl"),
        )
        out = compare(args)
        a = out["variants"][0]
        assert out["failed_variants"] == ["c"] and a["name"] == "a"
        assert a["answer_agreement"] == 0.5 and a["accuracy"] == 0.5 and a["free_text_similarity"] == 1.0
        assert out["variants"][1]["identical_outputs"] == 1.0
        assert "<svg" in (p / "o/r.html").read_text()
    print("selftest ok")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("plan")
    for k in ("variants", "prompts", "out"):
        s.add_argument(f"--{k}", required=True)
    for name in ("measure", "run"):
        m = sub.add_parser(name)
        for k in ("variant", "prompts", "max_tokens", "max_model_len", "seed", "out"):
            m.add_argument(f"--{k}", required=True)
        m.add_argument("--price_per_hour", default="0")
    c = sub.add_parser("compare")
    for k in ("variants", "results", "prompts", "table_json", "table_csv", "report", "answers"):
        c.add_argument(f"--{k}", required=True)
    sub.add_parser("selftest")
    a = ap.parse_args()
    if a.cmd == "plan":
        plan(a.variants, a.prompts, a.out)
    elif a.cmd == "measure":
        measure(a)
    elif a.cmd == "run":
        run(a)
    elif a.cmd == "compare":
        compare(a)
    else:
        selftest()


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
One HTML page for a fine-tuning run: base model against fine-tuned adapter on
the held-out set, the training loss curve, a few replies side by side, and
the run's hyperparameters, hardware and timings. Standard library only.

Usage:
    report.py --metrics metrics.json --samples samples.jsonl --summary train_summary.json \
        --out report.html [--n_samples 5]
"""

import argparse
import json
from html import escape

ROWS = [
    ("exact_match", "Exact match", lambda v: f"{v:.0%}", True),
    ("token_f1", "Token F1", lambda v: f"{v:.2f}", True),
    ("loss", "Held-out loss", lambda v: f"{v:.3f}", False),
    ("perplexity", "Perplexity", lambda v: f"{v:.2f}", False),
]

CSS = """
body{font:15px/1.5 system-ui,sans-serif;max-width:1000px;margin:2rem auto;padding:0 1rem;color:#1a1a1a}
h1{font-size:1.5rem;margin-bottom:.25rem}h2{font-size:1.1rem;margin-top:2rem}
.sub{color:#666;margin-top:0}
table{border-collapse:collapse;width:100%}td,th{padding:.4rem .6rem;border-bottom:1px solid #e5e5e5;text-align:left;vertical-align:top}
th{font-weight:600;color:#444}.num{text-align:right;font-variant-numeric:tabular-nums}
.better{color:#0a7d32;font-weight:600}
pre{white-space:pre-wrap;margin:0;font:13px/1.4 ui-monospace,monospace}
.sample{border:1px solid #e5e5e5;border-radius:8px;padding:.75rem;margin:.75rem 0}
.sample table td:first-child{width:8rem;color:#666}
.ok{color:#0a7d32}.no{color:#b42318}
"""


def loss_svg(history: list[dict], w: int = 640, h: int = 220, pad: int = 36) -> str:
    if len(history) < 2:
        return ""
    xs, ys = [p["step"] for p in history], [p["loss"] for p in history]
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
    sx = lambda x: pad + (x - x0) / ((x1 - x0) or 1) * (w - 2 * pad)  # noqa: E731
    sy = lambda y: h - pad - (y - y0) / ((y1 - y0) or 1) * (h - 2 * pad)  # noqa: E731
    pts = " ".join(f"{sx(x):.1f},{sy(y):.1f}" for x, y in zip(xs, ys))
    return (
        f'<svg viewBox="0 0 {w} {h}" width="100%" role="img" aria-label="Training loss by step">'
        f'<line x1="{pad}" y1="{h - pad}" x2="{w - pad}" y2="{h - pad}" stroke="#ccc"/>'
        f'<line x1="{pad}" y1="{pad}" x2="{pad}" y2="{h - pad}" stroke="#ccc"/>'
        f'<polyline points="{pts}" fill="none" stroke="#4B32C3" stroke-width="2"/>'
        f'<text x="{pad - 4}" y="{sy(y1) + 4:.1f}" font-size="11" text-anchor="end">{y1:.2f}</text>'
        f'<text x="{pad - 4}" y="{sy(y0) + 4:.1f}" font-size="11" text-anchor="end">{y0:.2f}</text>'
        f'<text x="{pad}" y="{h - pad + 16}" font-size="11">{x0}</text>'
        f'<text x="{w - pad}" y="{h - pad + 16}" font-size="11" text-anchor="end">step {x1}</text>'
        "</svg>"
    )


def table(rows: list[tuple[str, str]]) -> str:
    return "<table>" + "".join(f"<tr><th>{escape(k)}</th><td>{escape(str(v))}</td></tr>" for k, v in rows) + "</table>"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--metrics", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n_samples", type=int, default=5)
    args = ap.parse_args()
    m = json.load(open(args.metrics, encoding="utf-8"))
    s = json.load(open(args.summary, encoding="utf-8"))
    with open(args.samples, encoding="utf-8") as f:
        samples = [json.loads(line) for line in f if line.strip()][: args.n_samples]

    head = "<tr><th>Metric</th><th class=num>Base model</th><th class=num>Fine-tuned</th></tr>"
    body = ""
    for key, name, fmt, higher in ROWS:
        b, ft = m["base"][key], m["fine_tuned"][key]
        cls = ' class="num better"' if (ft > b if higher else ft < b) else ' class="num"'
        body += f"<tr><td>{name}</td><td class=num>{fmt(b)}</td><td{cls}>{fmt(ft)}</td></tr>"

    cards = ""
    for x in samples:
        mark = lambda ok: '<span class="ok">✓</span>' if ok else '<span class="no">✗</span>'  # noqa: E731
        cards += (
            f'<div class="sample"><pre>{escape(x["prompt"])}</pre><table>'
            f'<tr><td>Reference</td><td><pre>{escape(x["reference"])}</pre></td></tr>'
            f'<tr><td>Base {mark(x["base_match"])}</td><td><pre>{escape(x["base"])}</pre></td></tr>'
            f'<tr><td>Fine-tuned {mark(x["fine_tuned_match"])}</td><td><pre>{escape(x["fine_tuned"])}</pre></td></tr>'
            "</table></div>"
        )

    hp = s["hyperparameters"]
    hw = s["hardware"]
    run = [
        ("Base model", s["model_name"]),
        ("Method", s["method"]),
        ("Training examples", s["train_examples"]),
        ("Held-out examples", m["eval_examples"]),
        ("Trainable parameters", f"{s['trainable_parameters']:,} of {s['total_parameters']:,}"),
        ("Epochs / steps", f"{hp['epochs']:g} / {s['steps']}"),
        ("Learning rate", f"{hp['learning_rate']:g}"),
        ("Batch size", hp["batch_size"]),
        ("LoRA rank / alpha / dropout", f"{hp['lora_r']} / {hp['lora_alpha']} / {hp['lora_dropout']}"),
        ("Max tokens", hp["max_length"]),
        ("Seed", hp["seed"]),
        ("Device", hw["device"]),
        ("Training time", f"{s['train_seconds']:.0f} s"),
        ("Evaluation time", f"{m['seconds']:.0f} s"),
        ("Peak GPU memory", f"{s['peak_gpu_memory_gb']} GiB" if s["peak_gpu_memory_gb"] is not None else "n/a"),
        ("Versions", f"torch {hw['torch']} (CUDA {hw['cuda']}), transformers {hw['transformers']}, "
                     f"peft {hw['peft']}, bitsandbytes {hw['bitsandbytes']}"),
    ]

    html = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>Fine-tuning report: {escape(s['model_name'])}</title><style>{CSS}</style></head><body>
<h1>Fine-tuning report</h1><p class="sub">{escape(s['model_name'])} · {escape(s['method'])}</p>
<h2>Held-out set ({m['eval_examples']} examples)</h2><table>{head}{body}</table>
<h2>Training loss</h2>{loss_svg(s['loss_history'])}
<h2>Sample replies</h2>{cards}
<h2>Run</h2>{table(run)}
</body></html>"""
    with open(args.out, "w", encoding="utf-8") as f:
        f.write(html)


if __name__ == "__main__":
    main()

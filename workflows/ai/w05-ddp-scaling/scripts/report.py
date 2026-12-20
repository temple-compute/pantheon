#!/usr/bin/env python3
"""
Scaling table from every run's result.json: tokens/s per process count,
speedup and efficiency against one process, checkpoint and resume checks,
and the GPU run. Writes scaling.csv and report.html. Standard library only.

Usage:
    report.py --runs runs/ --gpu gpu/ --csv scaling.csv --out report.html
"""

import argparse
import csv
import json
from html import escape
from pathlib import Path

CSS = """
body{font:15px/1.5 system-ui,sans-serif;max-width:1000px;margin:2rem auto;padding:0 1rem;color:#1a1a1a}
h1{font-size:1.5rem;margin-bottom:.25rem}h2{font-size:1.1rem;margin-top:2rem}
.sub{color:#666;margin-top:0}
table{border-collapse:collapse;width:100%}td,th{padding:.4rem .6rem;border-bottom:1px solid #e5e5e5;text-align:left}
th{font-weight:600;color:#444}.num{text-align:right;font-variant-numeric:tabular-nums}
.ok{color:#0a7d32;font-weight:600}.bad{color:#b42318;font-weight:600}
"""

COLUMNS = [
    "processes", "backend", "device", "tokens_per_s", "speedup", "efficiency",
    "step_time_ms", "loss_at_checkpoint", "loss_at_end", "checkpoint_step",
    "resumed_from_step", "resume_exact",
]


def load(folder):
    return [json.loads(p.read_text()) for p in sorted(Path(folder).rglob("result.json"))]


def fmt(v, spec):
    return "" if v is None else format(v, spec)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--gpu", required=True)
    ap.add_argument("--csv", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    cpu = sorted(load(a.runs), key=lambda r: r["processes"])
    gpu = load(a.gpu)
    if not cpu:
        raise SystemExit(f"no result.json under {a.runs}")
    base = next((r for r in cpu if r["processes"] == 1), cpu[0])
    per_proc = base["tokens_per_s"] / base["processes"]
    for r in cpu:
        r["speedup"] = r["tokens_per_s"] / base["tokens_per_s"]
        r["efficiency"] = r["tokens_per_s"] / (per_proc * r["processes"])
    for r in gpu:
        r["speedup"] = r["efficiency"] = None

    Path(a.csv).parent.mkdir(parents=True, exist_ok=True)
    with open(a.csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        w.writerows(cpu + gpu)

    def row(r):
        exact = '<span class="ok">yes</span>' if r["resume_exact"] else '<span class="bad">no</span>'
        return (
            f"<tr><td class=num>{r['processes']}</td><td>{escape(r['backend'])}</td>"
            f"<td>{escape(r['device'])}</td><td class=num>{r['tokens_per_s']:,.0f}</td>"
            f"<td class=num>{fmt(r['speedup'], '.2f')}</td><td class=num>{fmt(r['efficiency'], '.0%')}</td>"
            f"<td class=num>{r['step_time_ms']:.1f}</td><td class=num>{r['loss_at_checkpoint']:.3f}</td>"
            f"<td class=num>{r['loss_at_end']:.3f}</td><td class=num>{r['resumed_from_step']}</td><td>{exact}</td></tr>"
        )

    head = (
        "<tr><th class=num>Processes</th><th>Backend</th><th>Device</th><th class=num>Tokens/s</th>"
        "<th class=num>Speedup</th><th class=num>Efficiency</th><th class=num>Step ms</th>"
        "<th class=num>Loss at checkpoint</th><th class=num>Loss at end</th>"
        "<th class=num>Resumed at step</th><th>Weights restored</th></tr>"
    )
    gpu_html = ""
    if gpu:
        g = gpu[0]
        extra = []
        if g.get("mfu") is not None:
            extra.append(f"MFU {g['mfu']:.1%} ({g['model_tflops_per_process']:.2f} model TFLOP/s)")
        if g.get("peak_gpu_memory_gb") is not None:
            extra.append(f"peak GPU memory {g['peak_gpu_memory_gb']:.2f} GB")
        if g.get("nccl"):
            extra.append(f"NCCL {escape(g['nccl'])}")
        gpu_html = (
            "<h2>GPU run</h2><table>" + head + "".join(row(r) for r in gpu) + "</table>"
            f"<p class=sub>{' · '.join(extra)}</p>"
        )
    html = f"""<!doctype html><html><head><meta charset="utf-8"><title>DDP scaling test</title>
<style>{CSS}</style></head><body>
<h1>DDP scaling test</h1>
<p class=sub>{base['parameters']:,} parameters · {base['steps']} steps per run, DCP checkpoint at step
{base['checkpoint_step']} and resume in a new torchrun launch · PyTorch {escape(base['torch'])}</p>
<h2>Processes on one CPU node (gloo)</h2>
<table>{head}{''.join(row(r) for r in cpu)}</table>
<p class=sub>Each process keeps its own batch ({base['global_batch_tokens'] // base['processes']:,} tokens per step),
so the ideal is tokens/s growing with the process count (efficiency 100%).
{base['threads_per_process']} CPU threads per process.</p>
{gpu_html}
</body></html>"""
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(html)
    print(Path(a.csv).read_text())


if __name__ == "__main__":
    main()

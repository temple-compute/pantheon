#!/usr/bin/env python3
"""
W-66 report: one HTML page for an ApproxNEB run.

Reads the barrier task's neb.json, barriers.csv, profiles.csv and
profile_fit.csv and writes a self-contained report.html: the lowest barrier,
one energy profile per hop (images and spline) and the barrier table.
stdlib only.

Usage:
    report.py --summary neb.json --barriers barriers.csv --profiles profiles.csv --curve profile_fit.csv --out report.html
    report.py --selftest
"""

import argparse
import csv
import html
import json
import sys
import tempfile
from pathlib import Path

W, H, PAD = 640, 260, 56


def _scale(lo: float, hi: float, a: float, b: float):
    span = (hi - lo) or 1.0
    return lambda v: a + (v - lo) / span * (b - a)


def profile_plot(hop: str, pts: list[dict], curve: list[dict], y0: float, y1: float) -> str:
    """Relative energy along the path: computed frames and the clamped spline."""
    sx, sy = _scale(0, 1, PAD, W - PAD), _scale(y0, y1, H - PAD, PAD)
    line = " ".join(f"{sx(float(r['fraction'])):.1f},{sy(float(r['relative_eV'])):.1f}" for r in curve)
    dots = "".join(
        f'<circle cx="{sx(float(r["fraction"])):.1f}" cy="{sy(float(r["relative_eV"])):.1f}" r="4" fill="var(--accent)">'
        f'<title>frame {r["frame"]}: {float(r["relative_eV"]):+.4f} eV</title></circle>' for r in pts)
    zero = f'<line x1="{PAD}" y1="{sy(0):.1f}" x2="{W - PAD}" y2="{sy(0):.1f}" stroke="var(--grid)" stroke-dasharray="4 3"/>'
    title = f"Hop {hop}"
    return f"""<figure><figcaption>{html.escape(title)}</figcaption>
<svg viewBox="0 0 {W} {H}" role="img" aria-label="{html.escape(title)} energy profile">
<line x1="{PAD}" y1="{H - PAD}" x2="{W - PAD}" y2="{H - PAD}" stroke="var(--grid)"/>
<line x1="{PAD}" y1="{PAD}" x2="{PAD}" y2="{H - PAD}" stroke="var(--grid)"/>
<text x="{PAD - 6}" y="{PAD + 4}" text-anchor="end">{y1:.3g}</text>
<text x="{PAD - 6}" y="{H - PAD}" text-anchor="end">{y0:.3g}</text>
<text x="{PAD}" y="{PAD - 14}" text-anchor="middle">E − E(start) (eV)</text>
<text x="{PAD}" y="{H - PAD + 16}" text-anchor="middle">0</text>
<text x="{W - PAD}" y="{H - PAD + 16}" text-anchor="middle">1</text>
<text x="{W / 2}" y="{H - PAD + 32}" text-anchor="middle">Reaction coordinate</text>
{zero}<polyline fill="none" stroke="var(--muted)" stroke-width="1.5" points="{line}"/>{dots}
</svg></figure>"""


def build(summary: Path, barriers: Path, profiles: Path, curve: Path, out: Path) -> int:
    """Write the report; returns the number of profiles plotted."""
    info = json.loads(summary.read_text())
    rows = list(csv.DictReader(barriers.open()))
    pts = list(csv.DictReader(profiles.open()))
    crv = list(csv.DictReader(curve.open()))
    ys = [float(r["relative_eV"]) for r in pts + crv] + [0.0]
    y0, y1 = min(ys), max(ys)
    plots = "".join(
        profile_plot(r["hop"], [p for p in pts if p["hop"] == r["hop"]], [c for c in crv if c["hop"] == r["hop"]], y0, y1)
        for r in rows if any(p["hop"] == r["hop"] for p in pts))
    cols = ("hop", "hop_distance_A", "method", "images_ok", "images_unconverged", "forward_barrier_eV",
            "reverse_barrier_eV", "state", "failure")
    head = "".join(f"<th>{h}</th>" for h in (
        "Hop", "Distance (Å)", "Path", "Images", "Not converged", "Forward (eV)", "Reverse (eV)", "State", "Failure"))
    body = "".join(
        "<tr>" + "".join(f"<td>{html.escape(r.get(k, '') if k != 'images_ok' else r[k] + '/' + r['images'])}</td>"
                         for k in cols) + "</tr>"
        for r in rows)
    best = info.get("min_forward_barrier_eV")
    if best is not None:
        lead = (f'<span class="big">E<sub>a</sub> = {best:.3f} eV</span> Lowest forward barrier of '
                f'{info["hops_ok"]} of {info["n_hops"]} hops,')
    else:
        lead = f'0 of {info["n_hops"]} hops completed,'
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>ApproxNEB ion migration</title>
<style>
:root {{ --bg:#faf9f6; --fg:#0f1419; --accent:#b07d48; --muted:#1a2332; --grid:#c9c4b8; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#0f1419; --fg:#faf9f6; --accent:#d4a574; --muted:#8fa3bf; --grid:#3a4556; }} }}
body {{ background:var(--bg); color:var(--fg); font:15px/1.5 system-ui,sans-serif; max-width:720px; margin:2rem auto; padding:0 16px; }}
table {{ border-collapse:collapse; width:100%; margin:1rem 0; font-size:14px; }} th,td {{ text-align:left; padding:4px 8px; border-bottom:1px solid var(--grid); }}
th {{ font-weight:500; }} svg {{ width:100%; height:auto; }} svg text {{ fill:var(--fg); font-size:11px; }}
figure {{ margin:1.5rem 0; }} figcaption {{ font-weight:500; }} .big {{ font-size:1.6rem; font-weight:600; }}
.wrap {{ overflow-x:auto; }}
</style></head><body>
<h1>{html.escape(str(info["working_ion"]))} migration in {html.escape(str(info["host_formula"]))}</h1>
<p>{lead}
{info["nsites"]}-atom host, {html.escape(str(info["force_field"]))}.</p>
{plots}
<h2>Barriers</h2>
<div class="wrap"><table><tr>{head}</tr>{body}</table></div>
</body></html>"""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)
    return plots.count("<figure>")


def _selftest() -> None:
    """Build a report from a tiny fixture and check what it shows."""
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / "s.json").write_text(json.dumps({
            "working_ion": "Li", "force_field": "MACE-MP-0", "host_formula": "Si", "nsites": 8,
            "n_hops": 2, "hops_ok": 1, "min_forward_barrier_eV": 0.5021}))
        (d / "b.csv").write_text(
            "hop,hop_distance_A,method,images_ok,images,forward_barrier_eV,reverse_barrier_eV,energy_range_eV,state,failure\n"
            "0+1,2.352,linear,3,3,0.5021,0.5021,0.5,successful,\n"
            "0+2,1.0,linear,0,3,,,,failed,Linear distance traversed by working ion is below threshold.\n")
        (d / "p.csv").write_text("hop,frame,fraction,energy_eV,relative_eV\n"
                                 "0+1,0,0,-10,0\n0+1,2,0.5,-9.5,0.5\n0+1,4,1,-10,0\n")
        (d / "c.csv").write_text("hop,fraction,relative_eV\n0+1,0,0\n0+1,0.5,0.5021\n0+1,1,0\n")
        n = build(d / "s.json", d / "b.csv", d / "p.csv", d / "c.csv", d / "r.html")
        page = (d / "r.html").read_text()
        assert n == 1, n
        assert "E<sub>a</sub> = 0.502 eV" in page and "1 of 2 hops" in page, page
        assert page.count("<circle") == 3 and page.count("<polyline") == 1, page
        assert "3/3" in page and "below threshold" in page, page
        (d / "s.json").write_text(json.dumps({
            "working_ion": "Li", "force_field": "MACE-MP-0", "host_formula": "Si", "nsites": 8,
            "n_hops": 2, "hops_ok": 0, "min_forward_barrier_eV": None}))
        build(d / "s.json", d / "b.csv", d / "p.csv", d / "c.csv", d / "r.html")
        page = (d / "r.html").read_text()
        assert "0 of 2 hops completed" in page and "Lowest" not in page, page
    print("report.py selftest: OK")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build the ApproxNEB report.")
    for k in ("summary", "barriers", "profiles", "curve", "out"):
        parser.add_argument(f"--{k}", type=Path)
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args(argv)
    if args.selftest:
        _selftest()
        return 0
    if not all((args.summary, args.barriers, args.profiles, args.curve, args.out)):
        parser.error("--summary, --barriers, --profiles, --curve and --out are required")
    n = build(args.summary, args.barriers, args.profiles, args.curve, args.out)
    print(f"report: {n} profiles -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

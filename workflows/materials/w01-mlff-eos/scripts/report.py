#!/usr/bin/env python3
"""
W-60 report: one HTML page for an equation-of-state run.

Reads the fit task's eos.json, eos_points.csv, eos_curve.csv and
eos_fits.csv and writes a self-contained report.html: the Birch-Murnaghan
V0, B0 and B', an E-V plot (points and fitted curve), the fit residuals and
a table of all five EOS models. stdlib only.

Usage:
    report.py --summary eos.json --points eos_points.csv --curve eos_curve.csv --fits eos_fits.csv --out report.html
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


def _frame(title: str, xlabel: str, ylabel: str, x0: float, x1: float, y0: float, y1: float, body: str) -> str:
    return f"""<figure><figcaption>{html.escape(title)}</figcaption>
<svg viewBox="0 0 {W} {H}" role="img" aria-label="{html.escape(title)}">
<line x1="{PAD}" y1="{H - PAD}" x2="{W - PAD}" y2="{H - PAD}" stroke="var(--grid)"/>
<line x1="{PAD}" y1="{PAD}" x2="{PAD}" y2="{H - PAD}" stroke="var(--grid)"/>
<text x="{PAD - 6}" y="{PAD + 4}" text-anchor="end">{y1:.4g}</text>
<text x="{PAD - 6}" y="{H - PAD}" text-anchor="end">{y0:.4g}</text>
<text x="{PAD}" y="{PAD - 14}" text-anchor="middle">{html.escape(ylabel)}</text>
<text x="{PAD}" y="{H - PAD + 16}" text-anchor="middle">{x0:.4g}</text>
<text x="{W - PAD}" y="{H - PAD + 16}" text-anchor="middle">{x1:.4g}</text>
<text x="{W / 2}" y="{H - PAD + 32}" text-anchor="middle">{html.escape(xlabel)}</text>
{body}
</svg></figure>"""


def ev_plot(points: list[dict], curve: list[dict], relaxed: tuple[float, float]) -> str:
    """Fitted Birch-Murnaghan curve, computed points and the relaxed cell."""
    vx = [float(r["volume_A3"]) for r in points + curve] + [relaxed[0]]
    ey = [float(r["energy_eV"]) for r in points] + [float(r["birch_murnaghan_eV"]) for r in curve] + [relaxed[1]]
    x0, x1, y0, y1 = min(vx), max(vx), min(ey), max(ey)
    sx, sy = _scale(x0, x1, PAD, W - PAD), _scale(y0, y1, H - PAD, PAD)
    line = " ".join(f"{sx(float(r['volume_A3'])):.1f},{sy(float(r['birch_murnaghan_eV'])):.1f}" for r in curve)
    dots = "".join(
        f'<circle cx="{sx(float(r["volume_A3"])):.1f}" cy="{sy(float(r["energy_eV"])):.1f}" r="4" fill="var(--accent)">'
        f'<title>V={r["volume_A3"]} Å³, E={r["energy_eV"]} eV</title></circle>' for r in points)
    rel = (f'<rect x="{sx(relaxed[0]) - 4:.1f}" y="{sy(relaxed[1]) - 4:.1f}" width="8" height="8" fill="none" '
           f'stroke="var(--fg)"><title>relaxed cell V={relaxed[0]:.4f} Å³</title></rect>')
    body = f'<polyline fill="none" stroke="var(--muted)" stroke-width="1.5" points="{line}"/>{dots}{rel}'
    return _frame("Energy vs volume", "Volume (Å³)", "E (eV)", x0, x1, y0, y1, body)


def residual_plot(points: list[dict]) -> str:
    """Point minus Birch-Murnaghan fit, per atom."""
    vx = [float(r["volume_A3"]) for r in points]
    ry = [float(r["bm_residual_meV_per_atom"]) for r in points]
    lim = max(max(abs(y) for y in ry), 1e-3)
    sx, sy = _scale(min(vx), max(vx), PAD + 10, W - PAD - 10), _scale(-lim, lim, H - PAD, PAD)
    zero = f'<line x1="{PAD}" y1="{sy(0):.1f}" x2="{W - PAD}" y2="{sy(0):.1f}" stroke="var(--grid)" stroke-dasharray="4 3"/>'
    bars = "".join(
        f'<line x1="{sx(v):.1f}" y1="{sy(0):.1f}" x2="{sx(v):.1f}" y2="{sy(y):.1f}" stroke="var(--accent)" stroke-width="3">'
        f"<title>{y:+.4f} meV/atom</title></line>" for v, y in zip(vx, ry, strict=True))
    return _frame("Fit residual (Birch-Murnaghan)", "Volume (Å³)", "meV/atom", min(vx), max(vx), -lim, lim, zero + bars)


def build(summary: Path, points: Path, curve: Path, fits: Path, out: Path) -> int:
    """Write the report; returns the number of E-V points plotted."""
    info = json.loads(summary.read_text())
    pts = list(csv.DictReader(points.open()))
    crv = list(csv.DictReader(curve.open()))
    if not pts or not crv:
        raise ValueError("no E-V points or fitted curve")
    rows = list(csv.DictReader(fits.open()))
    head = "".join(f"<th>{h}</th>" for h in ("Model", "V0 (Å³)", "E0 (eV)", "B0 (GPa)", "B′"))
    body = "".join(
        "<tr>" + "".join(f"<td>{html.escape(r[k]) or 'fit failed'}</td>" for k in ("model", "V0_A3", "E0_eV", "B0_GPa", "B1")) + "</tr>"
        for r in rows)
    ptab = "".join(
        "<tr>" + "".join(f"<td>{html.escape(r[k])}</td>" for k in ("volume_A3", "linear_strain", "energy_eV", "bm_residual_meV_per_atom")) + "</tr>"
        for r in pts)
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Equation of state</title>
<style>
:root {{ --bg:#faf9f6; --fg:#0f1419; --accent:#b07d48; --muted:#1a2332; --grid:#c9c4b8; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#0f1419; --fg:#faf9f6; --accent:#d4a574; --muted:#8fa3bf; --grid:#3a4556; }} }}
body {{ background:var(--bg); color:var(--fg); font:15px/1.5 system-ui,sans-serif; max-width:720px; margin:2rem auto; padding:0 16px; }}
table {{ border-collapse:collapse; width:100%; margin:1rem 0; }} th,td {{ text-align:left; padding:4px 8px; border-bottom:1px solid var(--grid); }}
th {{ font-weight:500; }} svg {{ width:100%; height:auto; }} svg text {{ fill:var(--fg); font-size:11px; }}
figure {{ margin:1.5rem 0; }} figcaption {{ font-weight:500; }} .big {{ font-size:1.6rem; font-weight:600; }}
</style></head><body>
<h1>Equation of state: {html.escape(str(info["formula"]))}</h1>
<p><span class="big">B0 = {info["B0_GPa"]:.1f} GPa</span>, B′ = {info["B1"]:.2f}, V0 = {info["V0_A3"]:.3f} Å³
({info["V0_per_atom_A3"]:.3f} Å³/atom). Birch-Murnaghan fit of {info["n_points"]} points (the relaxed cell and the fixed-volume relaxes),
{info["nsites"]} atoms, {html.escape(str(info["force_field"]))}.</p>
{ev_plot(pts, crv, (float(info["relaxed_V0_A3"]), float(info["relaxed_E0_eV"])))}
{residual_plot(pts)}
<h2>EOS models</h2>
<table><tr>{head}</tr>{body}</table>
<h2>Points</h2>
<table><tr><th>V (Å³)</th><th>Linear strain</th><th>E (eV)</th><th>Residual (meV/atom)</th></tr>{ptab}</table>
</body></html>"""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)
    return len(pts)


def _selftest() -> None:
    """Build a report from a tiny fixture and check what it shows."""
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / "eos.json").write_text(json.dumps({
            "formula": "Si", "nsites": 2, "force_field": "MACE-MP-0", "n_points": 3, "relaxed_V0_A3": 40.6,
            "relaxed_E0_eV": -10.68, "V0_A3": 40.6, "V0_per_atom_A3": 20.3, "E0_eV": -10.68, "B0_GPa": 88.04, "B1": 4.2}))
        (d / "p.csv").write_text("volume_A3,linear_strain,energy_eV,energy_per_atom_eV,bm_residual_meV_per_atom\n"
                                 "38,-0.02,-10.6,-5.3,0.1\n40.6,0,-10.68,-5.34,-0.2\n43,0.02,-10.62,-5.31,0.05\n")
        (d / "c.csv").write_text("volume_A3,birch_murnaghan_eV\n38,-10.6\n40.6,-10.68\n43,-10.62\n")
        (d / "f.csv").write_text("model,V0_A3,E0_eV,B0_GPa,B1\nbirch_murnaghan,40.6,-10.68,88.04,4.2\nvinet,,,,\n")
        n = build(d / "eos.json", d / "p.csv", d / "c.csv", d / "f.csv", d / "r.html")
        page = (d / "r.html").read_text()
        assert n == 3, n
        assert "B0 = 88.0 GPa" in page and "B′ = 4.20" in page and "Si" in page, page
        assert page.count("<circle") == 3 and page.count("<polyline") == 1 and page.count("<svg") == 2, page
        assert "fit failed" in page and ">0.2<" in page, "residual axis is symmetric about 0"
    print("report.py selftest: OK")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build the EOS report.")
    for k in ("summary", "points", "curve", "fits", "out"):
        parser.add_argument(f"--{k}", type=Path)
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args(argv)
    if args.selftest:
        _selftest()
        return 0
    if not all((args.summary, args.points, args.curve, args.fits, args.out)):
        parser.error("--summary, --points, --curve, --fits and --out are required")
    n = build(args.summary, args.points, args.curve, args.fits, args.out)
    print(f"report.py: plotted {n} points to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

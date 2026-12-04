#!/usr/bin/env python3
"""
Report: one HTML page for an elastic tensor run.

Reads the fit task's ``elastic_tensor.csv``, ``fit_points.csv`` and
``summary.json`` and writes a self-contained ``report.html``: the moduli, the
6x6 tensor as a colored grid and stress against applied strain per Voigt
component (inline SVG).

stdlib only.

Usage:
    report.py --tensor elastic_tensor.csv --points fit_points.csv --summary summary.json --out report.html
    report.py --selftest
"""

import argparse
import csv
import html
import json
import sys
import tempfile
from pathlib import Path

VOIGT = ["xx", "yy", "zz", "yz", "xz", "xy"]
COLORS = ["#b07d48", "#3b6ea5", "#5a8f4e", "#a5473b", "#7a5aa5", "#4e8f8a"]


def grid(c: list[list[float]]) -> str:
    """The 6x6 tensor as cells shaded by magnitude."""
    cell, pad = 64, 28
    vmax = max(abs(x) for row in c for x in row) or 1.0
    parts = []
    for i, row in enumerate(c):
        parts.append(f'<text x="{pad - 8}" y="{pad + i * cell + cell / 2 + 4}" text-anchor="end">{i + 1}</text>')
        parts.append(f'<text x="{pad + i * cell + cell / 2}" y="{pad - 8}" text-anchor="middle">{i + 1}</text>')
        for j, v in enumerate(row):
            a, label = abs(v) / vmax, f"{v:.1f}".replace("-0.0", "0.0")
            fill = "var(--accent)" if v >= 0 else "var(--neg)"
            parts.append(
                f'<rect x="{pad + j * cell}" y="{pad + i * cell}" width="{cell - 2}" height="{cell - 2}" '
                f'fill="{fill}" fill-opacity="{0.08 + 0.8 * a:.2f}"><title>C{i + 1}{j + 1} = {v:.2f} GPa</title></rect>'
                f'<text x="{pad + j * cell + cell / 2 - 1}" y="{pad + i * cell + cell / 2 + 4}" text-anchor="middle">{label}</text>')
    size = pad + 6 * cell
    return (f'<figure><figcaption>Elastic tensor C<sub>ij</sub> (GPa, IEEE, Voigt order {", ".join(VOIGT)})</figcaption>'
            f'<svg viewBox="0 0 {size} {size}" style="max-width:420px" role="img" aria-label="Elastic tensor">{"".join(parts)}</svg></figure>')


def scatter(points: list[dict]) -> str:
    """Stress against strain for the strained Voigt component of each fit point."""
    W, H, PAD = 640, 300, 52
    series: dict[int, list[tuple[float, float]]] = {}
    for p in points:
        e = [float(p[f"strain_{k}"]) for k in range(1, 7)]
        k = max(range(6), key=lambda i: abs(e[i]))
        series.setdefault(k, []).append((e[k], float(p[f"stress_GPa_{k + 1}"])))
    xs = [x for s in series.values() for x, _ in s] + [0.0]
    ys = [y for s in series.values() for _, y in s] + [0.0]
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
    sx = lambda x: PAD + (x - x0) / ((x1 - x0) or 1) * (W - 2 * PAD)  # noqa: E731
    sy = lambda y: H - PAD - (y - y0) / ((y1 - y0) or 1) * (H - 2 * PAD)  # noqa: E731
    marks, legend = [], []
    for k, pts in sorted(series.items()):
        pts.sort()
        color = COLORS[k]
        line = " ".join(f"{sx(x):.1f},{sy(y):.1f}" for x, y in pts)
        marks.append(f'<polyline fill="none" stroke="{color}" stroke-width="1.2" points="{line}"/>')
        # Rings of decreasing size keep symmetry-equal components visible.
        marks += [f'<circle cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="{7 - k}" fill="none" stroke="{color}" stroke-width="1.5"><title>ε{VOIGT[k]}={x:.4f}, σ{VOIGT[k]}={y:.3f} GPa</title></circle>' for x, y in pts]
        legend.append(f'<span style="color:{color}">○</span> {VOIGT[k]}')
    return f"""<figure><figcaption>Stress against strain per component <small>({" · ".join(legend)})</small></figcaption>
<svg viewBox="0 0 {W} {H}" role="img" aria-label="Stress against strain">
<line x1="{PAD}" y1="{sy(0):.1f}" x2="{W - PAD}" y2="{sy(0):.1f}" stroke="var(--grid)"/>
<line x1="{sx(0):.1f}" y1="{PAD}" x2="{sx(0):.1f}" y2="{H - PAD}" stroke="var(--grid)"/>
<text x="{PAD - 6}" y="{PAD + 4}" text-anchor="end">{y1:.3g}</text>
<text x="{PAD - 6}" y="{H - PAD}" text-anchor="end">{y0:.3g}</text>
<text x="{PAD - 6}" y="{PAD - 14}" text-anchor="start">σ (GPa)</text>
<text x="{PAD}" y="{H - PAD + 18}" text-anchor="middle">{x0:.3g}</text>
<text x="{W - PAD}" y="{H - PAD + 18}" text-anchor="middle">{x1:.3g}</text>
<text x="{W / 2}" y="{H - PAD + 18}" text-anchor="middle">strain ε (tensor)</text>
{"".join(marks)}
</svg></figure>"""


def build(tensor: Path, points: Path, summary: Path, out: Path) -> int:
    """Write the report; returns the number of fit points plotted."""
    c = [[float(x) for x in row[1:]] for row in list(csv.reader(tensor.open()))[1:]]
    if len(c) != 6 or any(len(r) != 6 for r in c):
        raise ValueError(f"{tensor} is not a 6x6 tensor")
    pts = list(csv.DictReader(points.open()))
    info = json.loads(summary.read_text())
    table = "".join(
        f"<tr><th>{html.escape(k.replace('_', ' '))}</th><td>{html.escape(str(v))}</td></tr>" for k, v in info.items()
    )
    stable = "stable" if info["stable"] else "unstable"
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Elastic tensor report</title>
<style>
:root {{ --bg:#faf9f6; --fg:#0f1419; --accent:#b07d48; --neg:#3b6ea5; --grid:#c9c4b8; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#0f1419; --fg:#faf9f6; --accent:#d4a574; --neg:#8fa3bf; --grid:#3a4556; }} }}
body {{ background:var(--bg); color:var(--fg); font:15px/1.5 system-ui,sans-serif; max-width:720px; margin:2rem auto; padding:0 16px; }}
table {{ border-collapse:collapse; width:100%; }} th,td {{ text-align:left; padding:4px 8px; border-bottom:1px solid var(--grid); }}
th {{ font-weight:500; width:40%; }} svg {{ width:100%; height:auto; }} svg text {{ fill:var(--fg); font-size:11px; }}
figure {{ margin:1.5rem 0; }} figcaption {{ font-weight:500; }} .big {{ font-size:1.6rem; font-weight:600; }}
</style></head><body>
<h1>Elastic tensor of {html.escape(str(info.get("formula")))}</h1>
<p><span class="big">K<sub>VRH</sub> {info["K_VRH_GPa"]} GPa · G<sub>VRH</sub> {info["G_VRH_GPa"]} GPa</span><br>
Mechanically <b>{stable}</b> (smallest eigenvalue of C {info["min_eigenvalue_GPa"]} GPa), {info.get("n_deformations")} deformations, {len(pts)} fit points.</p>
{grid(c)}
{scatter(pts)}
<table>{table}</table>
</body></html>"""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)
    return len(pts)


def _selftest() -> None:
    """Build a report from a tiny fixture and check what it shows."""
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        c = [[166, 64, 64, 0, 0, 0], [64, 166, 64, 0, 0, 0], [64, 64, 166, 0, 0, 0],
             [0, 0, 0, 80, 0, 0], [0, 0, 0, 0, 80, 0], [0, 0, 0, 0, 0, 80]]
        (d / "c.csv").write_text("C_GPa,1,2,3,4,5,6\n" + "".join(f"{i + 1},{','.join(map(str, r))}\n" for i, r in enumerate(c)))
        head = "point," + ",".join(f"strain_{k}" for k in range(1, 7)) + "," + ",".join(f"stress_GPa_{k}" for k in range(1, 7))
        (d / "p.csv").write_text(head + "\n0,0.01,0,0,0,0,0,1.66,0.64,0.64,0,0,0\n1,-0.01,0,0,0,0,0,-1.66,-0.64,-0.64,0,0,0\n"
                                 "2,0,0,0,0.005,0,0,0,0,0,0.8,0,0\n")
        (d / "s.json").write_text(json.dumps({"formula": "Si", "K_VRH_GPa": 98.0, "G_VRH_GPa": 66.8, "stable": True,
                                              "min_eigenvalue_GPa": 80.0, "n_deformations": 6}))
        n = build(d / "c.csv", d / "p.csv", d / "s.json", d / "r.html")
        page = (d / "r.html").read_text()
        assert n == 3, n
        assert "K<sub>VRH</sub> 98.0 GPa" in page and "<b>stable</b>" in page, page
        assert page.count("<rect") == 36 and page.count("<circle") == 3, (page.count("<rect"), page.count("<circle"))
        assert page.count("<polyline") == 2 and ">166.0<" in page
    print("report.py selftest: OK")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build the elastic tensor report.")
    parser.add_argument("--tensor", type=Path)
    parser.add_argument("--points", type=Path)
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args(argv)
    if args.selftest:
        _selftest()
        return 0
    if not (args.tensor and args.points and args.summary and args.out):
        parser.error("--tensor, --points, --summary and --out are required")
    n = build(args.tensor, args.points, args.summary, args.out)
    print(f"report.py: plotted {n} fit points to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

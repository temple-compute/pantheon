#!/usr/bin/env python3
"""Relax and stability screen report: one self-contained HTML page.

Reads the hull task's screen.csv and hull.json. Plots formation energy
against composition with the hull (binary systems only) and the energy above
the hull per structure, then the full table. stdlib only.

Usage:
    report.py --screen screen.csv --hull hull.json --ff NAME --out report.html
    report.py --selftest
"""

import argparse
import csv
import html
import json
import sys
import tempfile
from pathlib import Path

W, PAD = 640, 56


def hull_plot(h: dict) -> str:
    """Formation energy vs atomic fraction of the second element, hull as a line."""
    pts, H = h["points"], 300
    ys = [p["e_form"] for p in pts] + [0.0]
    lo, hi = min(ys), max(ys)
    span = (hi - lo) or 1.0
    lo, hi = lo - 0.08 * span, hi + 0.08 * span
    X = lambda x: PAD + x * (W - 2 * PAD)  # noqa: E731
    Y = lambda y: H - PAD - (y - lo) / (hi - lo) * (H - 2 * PAD)  # noqa: E731
    line = " ".join(f"{X(x):.1f},{Y(y):.1f}" for x, y in h["hull"])
    dots = "".join(
        f'<circle cx="{X(p["x"]):.1f}" cy="{Y(p["e_form"]):.1f}" r="{5 if p["on_hull"] else 4}" '
        f'fill="{"var(--accent)" if p["on_hull"] else "none"}" stroke="{"var(--accent)" if p["on_hull"] else "var(--muted)"}" stroke-width="1.5">'
        f'<title>{html.escape(p["name"])}: {p["e_form"]:+.3f} eV/atom, {p["e_above_hull"]:.3f} above hull</title></circle>'
        for p in pts
    )
    # Alternate below/above so neighbouring hull labels do not overlap.
    labels = "".join(
        f'<text x="{X(p["x"]):.1f}" y="{Y(p["e_form"]) + (16 if i % 2 == 0 else -9):.1f}" text-anchor="middle">{html.escape(p["name"])}</text>'
        for i, p in enumerate(sorted((p for p in pts if p["on_hull"]), key=lambda p: p["x"]))
    )
    a, b = h["elements"]
    return f"""<figure><figcaption>Formation energy and convex hull</figcaption>
<svg viewBox="0 0 {W} {H}" role="img" aria-label="Formation energy against composition with the convex hull">
<line x1="{PAD}" y1="{Y(0):.1f}" x2="{W - PAD}" y2="{Y(0):.1f}" stroke="var(--grid)"/>
<line x1="{PAD}" y1="{PAD}" x2="{PAD}" y2="{H - PAD}" stroke="var(--grid)"/>
<text x="{PAD - 6}" y="{Y(hi) + 4:.1f}" text-anchor="end">{hi:.2f}</text>
<text x="{PAD - 6}" y="{Y(0) + 4:.1f}" text-anchor="end">0</text>
<text x="{PAD - 6}" y="{Y(lo) + 4:.1f}" text-anchor="end">{lo:.2f}</text>
<text x="{PAD - 6}" y="{PAD - 14}" text-anchor="start">eV/atom</text>
<text x="{PAD}" y="{H - PAD + 18}" text-anchor="middle">{a}</text>
<text x="{W - PAD}" y="{H - PAD + 18}" text-anchor="middle">{b}</text>
<text x="{W / 2}" y="{H - PAD + 18}" text-anchor="middle">x({b})</text>
<polyline fill="none" stroke="var(--accent)" stroke-width="1.5" points="{line}"/>
{dots}{labels}
</svg></figure>"""


def bars(rows: list[dict]) -> str:
    """Energy above hull per library structure, lowest first."""
    rows = [r for r in rows if r["source"] == "library" and r["e_above_hull_eV_atom"]]
    bh, top = 20, 12
    H = top + bh * len(rows) + 28
    left = 170
    mx = max(float(r["e_above_hull_eV_atom"]) for r in rows) or 0.1
    out = []
    for i, r in enumerate(rows):
        e = float(r["e_above_hull_eV_atom"])
        y = top + i * bh
        w = e / mx * (W - left - 70)
        out.append(
            f'<text x="{left - 8}" y="{y + 14}" text-anchor="end">{html.escape(r["name"])}</text>'
            f'<rect x="{left}" y="{y + 3}" width="{max(w, 1.5):.1f}" height="{bh - 6}" fill="{"var(--accent)" if r["on_hull"] == "True" else "var(--muted)"}"/>'
            f'<text x="{left + max(w, 1.5) + 6:.1f}" y="{y + 14}">{e:.3f}</text>'
        )
    return f"""<figure><figcaption>Energy above hull (eV/atom)</figcaption>
<svg viewBox="0 0 {W} {H}" role="img" aria-label="Energy above hull per structure">
<line x1="{left}" y1="{top}" x2="{left}" y2="{H - 28}" stroke="var(--grid)"/>
{''.join(out)}
</svg></figure>"""


def build(screen: Path, hull: Path, ff: str, out: Path) -> int:
    rows = list(csv.DictReader(screen.open()))
    if not rows:
        raise ValueError(f"{screen} has no rows")
    h = json.loads(hull.read_text())
    head = "".join(f"<th>{html.escape(c)}</th>" for c in rows[0])
    body = "".join(
        "<tr>" + "".join(f"<td>{html.escape(v)}</td>" for v in r.values()) + "</tr>" for r in rows
    )
    stable = ", ".join(h["stable"]) or "none"
    unconv = h.get("unconverged") or []
    unconv = f" Not converged, left out of the hull: {html.escape(', '.join(unconv))}." if unconv else ""
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Stability screen</title>
<style>
:root {{ --bg:#faf9f6; --fg:#0f1419; --accent:#b07d48; --muted:#5b6b80; --grid:#c9c4b8; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#0f1419; --fg:#faf9f6; --accent:#d4a574; --muted:#8fa3bf; --grid:#3a4556; }} }}
body {{ background:var(--bg); color:var(--fg); font:15px/1.5 system-ui,sans-serif; max-width:760px; margin:2rem auto; padding:0 16px; }}
.wrap {{ overflow-x:auto; }} table {{ border-collapse:collapse; font-size:13px; white-space:nowrap; }}
th,td {{ text-align:left; padding:3px 8px; border-bottom:1px solid var(--grid); }} th {{ font-weight:500; }}
svg {{ width:100%; height:auto; }} svg text {{ fill:var(--fg); font-size:11px; }}
figure {{ margin:1.5rem 0; }} figcaption {{ font-weight:500; }} .big {{ font-size:1.6rem; font-weight:600; }}
</style></head><body>
<h1>{html.escape("-".join(h["elements"]))} stability screen</h1>
<p><span class="big">{h["n_on_hull"]} of {h["n_library"]}</span> structures on the hull with {html.escape(ff)}: {html.escape(stable)}.{unconv}</p>
{hull_plot(h) if len(h["elements"]) == 2 else ""}
{bars(rows)}
<div class="wrap"><table><tr>{head}</tr>{body}</table></div>
</body></html>"""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)
    return len(rows)


def _selftest() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / "s.csv").write_text(
            "name,source,formula,n_atoms,spg_initial,spg_final,volume_change_pct,n_steps,converged,"
            "energy_per_atom_eV,e_form_eV_atom,e_above_hull_eV_atom,on_hull\n"
            "AB,library,AB,2,Pm-3m,Pm-3m,1.0,5,True,-1.8,-0.3,0.0,True\n"
            "A,reference,A,1,Fm-3m,Fm-3m,0.5,3,True,-1.0,0.0,0.0,True\n"
            "AB_b,library,AB,2,Fm-3m,Fm-3m,2.0,9,True,-1.7,-0.2,0.1,False\n"
            "AB_x,library,AB,2,Fm-3m,Fm-3m,2.0,500,False,-2.5,,,False\n"
        )
        pts = [{"name": "A", "x": 0, "e_form": 0, "e_above_hull": 0, "on_hull": True},
               {"name": "AB", "x": 0.5, "e_form": -0.3, "e_above_hull": 0, "on_hull": True},
               {"name": "AB_b", "x": 0.5, "e_form": -0.2, "e_above_hull": 0.1, "on_hull": False},
               {"name": "B", "x": 1, "e_form": 0, "e_above_hull": 0, "on_hull": True}]
        h = {"elements": ["A", "B"], "n_library": 3, "n_on_hull": 1, "stable": ["AB (AB)"], "points": pts,
             "hull": [[0, 0], [0.5, -0.3], [1, 0]], "unconverged": ["AB_x"]}
        (d / "h.json").write_text(json.dumps(h))
        assert build(d / "s.csv", d / "h.json", "MACE-MP-0", d / "r.html") == 4
        page = (d / "r.html").read_text()
        assert "1 of 3</span>" in page and "AB (AB)" in page and "left out of the hull: AB_x" in page, page
        assert page.count("<circle") == 4 and page.count("<rect") == 2 and page.count("<tr>") == 5, page
        h["elements"] = ["A", "B", "C"]
        (d / "h.json").write_text(json.dumps(h))
        build(d / "s.csv", d / "h.json", "MACE-MP-0", d / "r.html")
        assert "<circle" not in (d / "r.html").read_text(), "hull plot is binary only"
    print("report.py selftest: OK")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Build the stability screen report.")
    p.add_argument("--screen", type=Path)
    p.add_argument("--hull", type=Path)
    p.add_argument("--ff", default="")
    p.add_argument("--out", type=Path)
    p.add_argument("--selftest", action="store_true")
    a = p.parse_args(argv)
    if a.selftest:
        _selftest()
        return 0
    if not (a.screen and a.hull and a.out):
        p.error("--screen, --hull and --out are required")
    n = build(a.screen, a.hull, a.ff, a.out)
    print(f"report.py: {n} rows to {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

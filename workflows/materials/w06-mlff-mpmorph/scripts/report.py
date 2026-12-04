#!/usr/bin/env python3
"""
W-65 report: one HTML page for an MPMorph run.

Reads the P-V fit, the production thermo trace, both RDFs and the quench
summary, and writes a self-contained report.html (inline SVG plots, tables)
plus summary.csv with the key numbers. stdlib only.

Usage:
    report.py --fit pv_fit.json --points pv_points.csv --curve pv_curve.csv --thermo production_thermo.csv \
        --rdf-liquid rdf_liquid.csv --rdf-quenched rdf_quenched.csv --quench quench.json \
        --out report.html --summary summary.csv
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
COLORS = ["var(--accent)", "var(--muted)"]


def read_csv(path: Path) -> list[dict]:
    rows = list(csv.DictReader(path.open()))
    if not rows:
        raise ValueError(f"{path} has no rows")
    return rows


def col(rows: list[dict], key: str) -> list[float]:
    return [float(r[key]) for r in rows]


def chart(title: str, xlabel: str, ylabel: str, lines: dict, dots: dict | None = None) -> str:
    """Line series {name: (xs, ys)} and point series {name: (xs, ys)} on shared axes."""
    dots = dots or {}
    allx = [x for xs, _ in [*lines.values(), *dots.values()] for x in xs]
    ally = [y for _, ys in [*lines.values(), *dots.values()] for y in ys]
    x0, x1, y0, y1 = min(allx), max(allx), min(ally), max(ally)
    sx = lambda v: PAD + (v - x0) / ((x1 - x0) or 1) * (W - 2 * PAD)  # noqa: E731
    sy = lambda v: H - PAD - (v - y0) / ((y1 - y0) or 1) * (H - 2 * PAD)  # noqa: E731
    body, legend = [], []
    for (name, (xs, ys)), color in zip(lines.items(), COLORS, strict=False):
        pts = " ".join(f"{sx(x):.1f},{sy(y):.1f}" for x, y in zip(xs, ys, strict=True))
        body.append(f'<polyline fill="none" stroke="{color}" stroke-width="1.5" points="{pts}"/>')
        legend.append(f'<span style="color:{color}">■</span> {html.escape(name)}')
    for name, (xs, ys) in dots.items():
        body += [f'<circle cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="4" fill="var(--fg)"><title>{x:.4g}, {y:.4g}</title></circle>'
                 for x, y in zip(xs, ys, strict=True)]
        legend.append(f"● {html.escape(name)}")
    zero = (f'<line x1="{PAD}" y1="{sy(0):.1f}" x2="{W - PAD}" y2="{sy(0):.1f}" stroke="var(--grid)" stroke-dasharray="4"/>'
            if y0 < 0 < y1 else "")
    return f"""<figure><figcaption>{html.escape(title)} <small>({" · ".join(legend)})</small></figcaption>
<svg viewBox="0 0 {W} {H}" role="img" aria-label="{html.escape(title)}">
<line x1="{PAD}" y1="{H - PAD}" x2="{W - PAD}" y2="{H - PAD}" stroke="var(--grid)"/>
<line x1="{PAD}" y1="{PAD}" x2="{PAD}" y2="{H - PAD}" stroke="var(--grid)"/>{zero}
<text x="{PAD - 6}" y="{PAD + 4}" text-anchor="end">{y1:.4g}</text>
<text x="{PAD - 6}" y="{H - PAD}" text-anchor="end">{y0:.4g}</text>
<text x="{PAD}" y="{PAD - 14}" text-anchor="middle">{html.escape(ylabel)}</text>
<text x="{PAD}" y="{H - PAD + 16}" text-anchor="middle">{x0:.4g}</text>
<text x="{W - PAD}" y="{H - PAD + 16}" text-anchor="middle">{x1:.4g}</text>
<text x="{W / 2}" y="{H - PAD + 32}" text-anchor="middle">{html.escape(xlabel)}</text>
{"".join(body)}
</svg></figure>"""


def table(rows: list[dict]) -> str:
    head = "".join(f"<th>{html.escape(k)}</th>" for k in rows[0])
    body = "".join("<tr>" + "".join(f"<td>{html.escape(str(v))}</td>" for v in r.values()) + "</tr>" for r in rows)
    return f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def fmt(v, nd: int = 3) -> str:
    return "n/a" if v is None else f"{v:.{nd}f}" if isinstance(v, float) else str(v)


def build(a: argparse.Namespace) -> dict:
    fit = json.loads(a.fit.read_text())
    q = json.loads(a.quench.read_text())
    points, curve, thermo = read_csv(a.points), read_csv(a.curve), read_csv(a.thermo)
    rl, rq = read_csv(a.rdf_liquid), read_csv(a.rdf_quenched)
    n = fit["n_atoms"]
    half = thermo[len(thermo) // 2:]
    summary = {
        "composition": fit["composition"], "n_atoms": n, "force_field": q.get("force_field"),
        "V0_A3": fit["V0"], "V0_per_atom_A3": fit["V0"] / n, "density_at_V0_g_cm3": fit["density_g_cm3"],
        "B0_GPa": fit["b0_GPa"], "B1": fit["b1"], "V0_bracketed": fit["bracketed"], "extra_mds": fit["extra_mds"],
        "production_T_mean_K": sum(col(half, "temperature_K")) / len(half),
        "production_P_mean_kbar": sum(col(half, "pressure_kbar")) / len(half),
        "quench": q["mode"], "amorphous_density_g_cm3": q["density_g_cm3"],
        "amorphous_E_per_atom_eV": q["energy_per_atom_eV"], "amorphous_E_temperature_K": q.get("final_temperature_K"),
    }
    t = col(thermo, "time_ps")
    plots = [
        chart("Pressure vs volume", "Volume (Å³)", "P (kbar)",
              {"Birch-Murnaghan fit": (col(curve, "volume_A3"), col(curve, "pressure_kbar"))},
              {"MD mean pressure": (col(points, "volume_A3"), col(points, "pressure_kbar"))}),
        chart("Production MD potential energy", "Time (ps)", "E (eV/atom)",
              {"Epot": (t, [e / n for e in col(thermo, "epot_eV")])}),
        chart("Production MD temperature", "Time (ps)", "T (K)", {"T": (t, col(thermo, "temperature_K"))}),
        chart("Radial distribution function", "r (Å)", "g(r)",
              {"liquid (production)": (col(rl, "r_A"), col(rl, "g_r")),
               f"amorphous ({q['mode']} quench)": (col(rq, "r_A"), col(rq, "g_r"))}),
    ]
    head = "".join(f"<tr><th>{html.escape(k.replace('_', ' '))}</th><td>{html.escape(fmt(v))}</td></tr>"
                   for k, v in summary.items())
    stages = [{k: fmt(v, 4) for k, v in s.items()} for s in q["stages"]]
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>MPMorph report</title>
<style>
:root {{ --bg:#faf9f6; --fg:#0f1419; --accent:#b07d48; --muted:#1a2332; --grid:#c9c4b8; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#0f1419; --fg:#faf9f6; --accent:#d4a574; --muted:#8fa3bf; --grid:#3a4556; }} }}
body {{ background:var(--bg); color:var(--fg); font:15px/1.5 system-ui, sans-serif; max-width:760px; margin:0 auto; padding:16px; }}
table {{ border-collapse:collapse; margin:8px 0 20px; font-variant-numeric:tabular-nums; }}
th, td {{ text-align:left; padding:3px 12px 3px 0; border-bottom:1px solid var(--grid); }}
svg {{ width:100%; height:auto; }} svg text {{ fill:var(--fg); font-size:11px; }}
figure {{ margin:20px 0; }} figcaption {{ font-weight:600; }} .scroll {{ overflow-x:auto; }}
</style></head><body>
<h1>MPMorph: amorphous {html.escape(fit["composition"])}</h1>
<table>{head}</table>
{"".join(plots)}
<h2>P-V points</h2>{table(points)}
<h2>Quench stages</h2>{table(stages)}
</body></html>"""
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(page)
    with a.summary.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["quantity", "value"])
        w.writerows([k, fmt(v, 4)] for k, v in summary.items())
    return summary


def selftest() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / "fit.json").write_text(json.dumps({"V0": 600.0, "b0_GPa": 50.0, "b1": 4.0, "bracketed": True,
                                                "extra_mds": 0, "density_g_cm3": 2.49, "n_atoms": 32,
                                                "composition": "Si"}))
        (d / "q.json").write_text(json.dumps({"mode": "fast", "force_field": "MACE-MP-0", "density_g_cm3": 2.3,
                                              "energy_per_atom_eV": -5.2, "stages": [
                                                  {"stage": "static", "temperature_K": 0, "energy_per_atom_eV": -5.2,
                                                   "volume_A3": 640.0, "density_g_cm3": 2.3}]}))
        (d / "p.csv").write_text("volume_A3,pressure_kbar,source\n500,40,grid\n600,0,grid\n700,-20,grid\n")
        (d / "c.csv").write_text("volume_A3,pressure_kbar\n500,40\n600,0\n700,-20\n")
        (d / "t.csv").write_text("step,time_ps,epot_eV,temperature_K,pressure_kbar\n"
                                 + "".join(f"{i},{i * 0.002},{-160 + i * 0.01},{3000 + i},{i % 3}\n" for i in range(10)))
        for name in ("rl", "rq"):
            (d / f"{name}.csv").write_text("r_A,g_r\n" + "".join(f"{1 + i * 0.1},{i % 4}\n" for i in range(30)))
        s = build(argparse.Namespace(fit=d / "fit.json", points=d / "p.csv", curve=d / "c.csv", thermo=d / "t.csv",
                                     rdf_liquid=d / "rl.csv", rdf_quenched=d / "rq.csv", quench=d / "q.json",
                                     out=d / "report.html", summary=d / "summary.csv"))
        page = (d / "report.html").read_text()
        assert page.count("<svg") == 4 and "Birch-Murnaghan fit" in page and "amorphous (fast quench)" in page
        assert abs(s["production_T_mean_K"] - 3007) < 1e-9 and abs(s["V0_per_atom_A3"] - 18.75) < 1e-9, s
        assert "B0_GPa,50.0000" in (d / "summary.csv").read_text()
    print("selftest ok")


def main() -> None:
    if "--selftest" in sys.argv:
        selftest()
        return
    p = argparse.ArgumentParser()
    for opt in ("--fit", "--points", "--curve", "--thermo", "--rdf-liquid", "--rdf-quenched", "--quench",
                "--out", "--summary"):
        p.add_argument(opt, type=Path, required=True)
    print(json.dumps(build(p.parse_args())))


if __name__ == "__main__":
    main()

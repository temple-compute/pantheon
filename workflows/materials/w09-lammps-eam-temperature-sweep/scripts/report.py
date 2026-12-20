"""Collect the temperature points into summary.csv and an HTML report (stdlib only)."""

import argparse
import csv
import html
import json
from pathlib import Path

KB = 8.617333262e-5  # eV/K
COLORS = {"heating": "#c2410c", "cooling": "#2563eb"}


def fit_line(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    den = sum((x - mx) ** 2 for x in xs)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den
    return my - b * mx, b


def svg_plot(title, xlabel, ylabel, series, w=520, h=320, log_y=False):
    """series: list of (label, color, [(x, y)], dashed)."""
    pts = [p for _, _, s, _ in series for p in s]
    if not pts:
        return ""
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    x0, x1 = min(xs), max(xs)
    y0, y1 = min(ys), max(ys)
    if x1 == x0:
        x1 = x0 + 1
    if y1 == y0:
        y1 = y0 + abs(y0) * 0.01 + 1e-9
    pad = (y1 - y0) * 0.08
    y0, y1 = y0 - pad, y1 + pad
    L, R, T, B = 70, 20, 30, 45
    sx = lambda x: L + (x - x0) / (x1 - x0) * (w - L - R)
    sy = lambda y: h - B - (y - y0) / (y1 - y0) * (h - T - B)
    out = [f'<svg viewBox="0 0 {w} {h}" width="{w}" height="{h}" xmlns="http://www.w3.org/2000/svg" font-family="sans-serif" font-size="11">']
    out.append(f'<text x="{w/2}" y="18" text-anchor="middle" font-size="13" font-weight="600">{html.escape(title)}</text>')
    out.append(f'<rect x="{L}" y="{T}" width="{w-L-R}" height="{h-T-B}" fill="none" stroke="#999"/>')
    for i in range(5):
        xv = x0 + (x1 - x0) * i / 4
        yv = y0 + (y1 - y0) * i / 4
        out.append(f'<text x="{sx(xv):.1f}" y="{h-B+14}" text-anchor="middle">{xv:.4g}</text>')
        out.append(f'<text x="{L-6}" y="{sy(yv)+4:.1f}" text-anchor="end">{yv:.4g}</text>')
    out.append(f'<text x="{(L+w-R)/2}" y="{h-8}" text-anchor="middle">{html.escape(xlabel)}</text>')
    out.append(f'<text x="14" y="{(T+h-B)/2}" text-anchor="middle" transform="rotate(-90 14 {(T+h-B)/2})">{html.escape(ylabel)}</text>')
    for k, (label, color, s, dashed) in enumerate(series):
        s = sorted(s)
        d = " ".join(f"{sx(x):.1f},{sy(y):.1f}" for x, y in s)
        dash = ' stroke-dasharray="5 3"' if dashed else ""
        out.append(f'<polyline points="{d}" fill="none" stroke="{color}" stroke-width="1.6"{dash}/>')
        if len(s) < 40:
            out += [f'<circle cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="3" fill="{color}"/>' for x, y in s]
        out.append(f'<text x="{L+8}" y="{T+14+k*14}" fill="{color}">{html.escape(label)}</text>')
    out.append("</svg>")
    return "\n".join(out)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--runs", required=True)
    p.add_argument("--setup", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--summary", required=True)
    a = p.parse_args()

    setup = json.loads(Path(a.setup).read_text())
    rows = []
    coex = []
    rdfs = {}
    for f in sorted(Path(a.runs).rglob("point.json")):
        d = json.loads(f.read_text())
        if "coexistence" in d:
            coex.append(d["coexistence"])
        for b in ("heating", "cooling"):
            r = d[b]
            rows.append(r)
            g = f.parent / b / "rdf.csv"
            if g.exists():
                with open(g) as fh:
                    rdfs[(b, r["T_target"])] = [(float(x["r_A"]), float(x["g"])) for x in csv.DictReader(fh)]
    if not rows:
        raise SystemExit("no temperature points found")
    rows.sort(key=lambda r: (r["branch"], r["T_target"]))
    coex.sort(key=lambda c: c["T_target"])
    grows = [c["T_target"] for c in coex if c["verdict"] == "solid grows"]
    melts = [c["T_target"] for c in coex if c["verdict"] == "melts"]
    tm_low = max(grows, default=None)
    tm_high = min((t for t in melts if tm_low is None or t > tm_low), default=None)
    cols = ["branch", "T_target", "T_mean", "phase", "density_g_cm3", "density_sd", "vol_A3_atom",
            "pe_eV_atom", "etotal_eV_atom", "D_cm2_s", "press_bar", "gr_peak", "lammps_version"]
    Path(a.summary).parent.mkdir(parents=True, exist_ok=True)
    with open(a.summary, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            w.writerow([r[c] for c in cols])

    heat = [r for r in rows if r["branch"] == "heating"]
    cool = [r for r in rows if r["branch"] == "cooling"]
    first_liquid = min((r["T_target"] for r in heat if r["phase"] == "liquid"), default=None)
    last_solid_cool = max((r["T_target"] for r in cool if r["phase"] == "solid"), default=None)

    # Solid-branch fits only where the crystal is stable: at or below the low end
    # of the coexistence bracket (higher heating points are superheated).
    solid = [r for r in heat if r["phase"] == "solid" and (tm_low is None or r["T_target"] <= tm_low)]
    fits = {}
    if len(solid) >= 2:
        ts = [r["T_mean"] for r in solid]
        _, dv = fit_line(ts, [r["vol_A3_atom"] for r in solid])
        _, de = fit_line(ts, [r["etotal_eV_atom"] for r in solid])
        v_mid = sum(r["vol_A3_atom"] for r in solid) / len(solid)
        fits["alpha_V_per_K"] = dv / v_mid
        fits["alpha_L_per_K"] = dv / v_mid / 3
        fits["cp_kB_per_atom"] = de / KB
        fits["T_range"] = [min(ts), max(ts)]
    # Volume change on melting at the low end of the bracket: the heating-branch
    # crystal against the cooling-branch (undercooled) liquid at the same temperature.
    liquid = [r for r in cool if r["phase"] == "liquid"]
    melt_jump = None
    if tm_low is not None:
        s_at = next((r for r in heat if r["T_target"] == tm_low and r["phase"] == "solid"), None)
        l_at = next((r for r in cool if r["T_target"] == tm_low and r["phase"] == "liquid"), None)
        if s_at and l_at:
            melt_jump = {
                "dV_percent": 100 * (l_at["vol_A3_atom"] - s_at["vol_A3_atom"]) / s_at["vol_A3_atom"],
                "at_K": tm_low,
                "measures": "liquid (cooling branch) vs crystal (heating branch) volume per atom at the low end of the coexistence bracket",
            }
    result = {
        "element": setup["element"],
        "potential_url": setup["url"],
        "heating_first_liquid_K": first_liquid,
        "cooling_last_solid_K": last_solid_cool,
        "solid_fits": fits,
        "melting_jump": melt_jump,
        "coexistence_Tm_between_K": [tm_low, tm_high],
        "coexistence": coex,
        "liquid_points_cooling": len(liquid),
        "lammps_version": rows[0].get("lammps_version"),
    }
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    (Path(a.out).parent / "sweep.json").write_text(json.dumps(result, indent=1))

    def series(key):
        return [
            (f"{b} branch", COLORS[b], [(r["T_target"], r[key]) for r in rows if r["branch"] == b], b == "cooling")
            for b in ("heating", "cooling")
        ]

    plots = [
        svg_plot("Density", "T (K)", "g/cm³", series("density_g_cm3")),
        svg_plot("Potential energy", "T (K)", "eV/atom", series("pe_eV_atom")),
        svg_plot("Diffusion coefficient", "T (K)", "cm²/s", series("D_cm2_s")),
        svg_plot("Volume", "T (K)", "Å³/atom", series("vol_A3_atom")),
    ]
    temps = sorted({k[1] for k in rdfs})
    pick = temps if len(temps) <= 5 else [temps[int(i * (len(temps) - 1) / 4)] for i in range(5)]
    ramp = ["#1e3a8a", "#2563eb", "#7c3aed", "#db2777", "#ea580c"]
    rdf_series = [
        (f"{int(t)} K", ramp[i % len(ramp)], rdfs[("heating", t)], False)
        for i, t in enumerate(pick)
        if ("heating", t) in rdfs
    ]
    plots.append(svg_plot("g(r), heating branch", "r (Å)", "g(r)", rdf_series, w=1060))

    el = html.escape(setup["element"])
    if tm_low is not None and tm_high is not None:
        tm_txt = (f"<p><b>Melting point (coexistence): between {tm_low:g} and {tm_high:g} K.</b> In a box that "
                  f"starts half crystal and half melt, the crystal grows at {tm_low:g} K and melts at "
                  f"{tm_high:g} K. Add temperatures between them to narrow it.</p>")
    else:
        tm_txt = ("<p>The coexistence runs did not bracket the melting point: extend the temperature range "
                  "or add points near the heating and cooling transitions.</p>")
    if first_liquid is None:
        window = "The crystal did not melt in the heating branch: raise the highest temperature."
    elif last_solid_cool is None:
        window = (f"The heating branch first melts at {first_liquid:g} K. The cooling branch stayed liquid at every "
                  f"temperature, so the lower bound comes only from the lowest temperature.")
    else:
        window = (f"Heating from the crystal first melts at {first_liquid:g} K; cooling from the melt is still "
                  f"solid at {last_solid_cool:g} K. The melting point of this potential lies between the cooling "
                  f"and heating transitions; superheating and undercooling widen this window, so use a "
                  f"solid-liquid coexistence run to pin it down.")
    fit_txt = ""
    if fits:
        fit_txt = (f"<p>Solid branch from {fits['T_range'][0]:.0f} to {fits['T_range'][1]:.0f} K: linear thermal "
                   f"expansion {fits['alpha_L_per_K']*1e6:.1f}×10⁻⁶ K⁻¹, heat capacity "
                   f"{fits['cp_kB_per_atom']:.2f} k<sub>B</sub>/atom (classical, from dE/dT).</p>")
    if melt_jump:
        fit_txt += (f"<p>Volume change on melting at {melt_jump['at_K']:g} K (cooling-branch liquid against "
                    f"heating-branch crystal): {melt_jump['dV_percent']:.1f} %.</p>")
    table = "".join(
        f"<tr><td>{r['branch']}</td><td>{r['T_target']:g}</td><td>{r['phase']}</td>"
        f"<td>{r['density_g_cm3']:.4f}</td><td>{r['vol_A3_atom']:.3f}</td><td>{r['pe_eV_atom']:.4f}</td>"
        f"<td>{r['D_cm2_s']:.2e}</td></tr>"
        for r in rows
    )
    coex_table = "".join(
        f"<tr><td>{c['T_target']:g}</td><td>{c['verdict']}</td><td>{c['delta_pe']:+.4f}</td>"
        f"<td>{'' if c['solid_fraction_end'] is None else format(c['solid_fraction_end'], '.2f')}</td></tr>"
        for c in coex
    )
    doc = f"""<!doctype html><html><head><meta charset="utf-8"><title>{el} temperature sweep</title>
<style>body{{font-family:sans-serif;max-width:1100px;margin:2em auto;color:#111}}
.grid{{display:flex;flex-wrap:wrap;gap:12px}}table{{border-collapse:collapse;font-size:13px}}
td,th{{border:1px solid #ddd;padding:3px 8px;text-align:right}}</style></head><body>
<h1>{el} temperature sweep</h1>
<p>EAM potential: <a href="{html.escape(setup['url'])}">{html.escape(setup['url'].rsplit('/', 1)[-1])}</a>,
{html.escape(setup['lattice'])} a₀ = {setup['a0']} Å. LAMMPS {html.escape(str(result['lammps_version']))}.</p>
{tm_txt}<p>{window}</p>{fit_txt}
<div class="grid">{''.join(plots)}</div>
<h2>Points</h2><table><tr><th>branch</th><th>T (K)</th><th>phase</th><th>density (g/cm³)</th>
<th>V (Å³/atom)</th><th>PE (eV/atom)</th><th>D (cm²/s)</th></tr>{table}</table>
<h2>Coexistence</h2><table><tr><th>T (K)</th><th>result</th><th>ΔPE (eV/atom)</th><th>solid fraction at end</th></tr>{coex_table}</table>
</body></html>"""
    Path(a.out).write_text(doc)


if __name__ == "__main__":
    main()

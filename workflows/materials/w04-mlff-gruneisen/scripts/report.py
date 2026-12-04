"""W-63 report: mode Grüneisen bands, gamma against frequency and the run tables.

Reads the gruneisen task outputs (gruneisen_doc.json, volumes.csv, modes.csv,
summary.json) and writes a self-contained report.html with base64 PNG plots.

Usage:
    report.py --gruneisen gruneisen/ --volumes volumes.csv --modes modes.csv --summary summary.json --out report.html
    report.py --selftest
"""

import argparse
import base64
import csv
import html
import io
import json
import sys
import tempfile
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

warnings.filterwarnings("ignore")


def png(fig) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    return f'<img alt="" src="data:image/png;base64,{base64.b64encode(buf.getvalue()).decode()}">'


def bands_plot(doc) -> str:
    from pymatgen.phonon.plotter import GruneisenPhononBSPlotter

    data = GruneisenPhononBSPlotter(doc.gruneisen_band_structure).bs_plot_data()
    ticks = data["ticks"]
    labels = [lbl.replace("GAMMA", "Γ").replace("$\\Gamma$", "Γ") for lbl in ticks["label"]]
    # Acoustic modes at Γ give 0/0 spikes; scale the axes to the 99th percentile of |γ|.
    allg = np.abs(np.concatenate([np.ravel(g) for g in data["gruneisen"]]))
    gmax = max(np.percentile(allg[np.isfinite(allg)], 99) * 1.2, 1e-6)
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11, 4), gridspec_kw={"wspace": 0.25})
    sc = None
    for dist, freqs, gams in zip(data["distances"], data["frequency"], data["gruneisen"], strict=True):
        for f, g in zip(freqs, gams, strict=True):
            ax.plot(dist, g, color="#b07d48", lw=1.2)
            sc = ax2.scatter(dist, f, c=g, cmap="coolwarm", vmin=-gmax, vmax=gmax, s=3)
    for a, title, ylabel in ((ax, "Mode Grüneisen parameter", "γ"), (ax2, "Bands coloured by γ", "Frequency (THz)")):
        for x in ticks["distance"]:
            a.axvline(x, color="#c9c4b8", lw=0.6)
        a.axhline(0, color="#1a2332", lw=0.6)
        a.set_xticks(ticks["distance"], labels)
        a.set_xlim(ticks["distance"][0], ticks["distance"][-1])
        a.set_ylabel(ylabel)
        a.set_title(title)
    ax.set_ylim(-gmax, gmax)
    fig.colorbar(sc, ax=ax2, label="γ")
    return png(fig)


def mesh_plot(rows: list[dict]) -> str:
    rows = [r for r in rows if r["gamma"]]  # empty for the acoustic modes at Γ
    f = [float(r["frequency_THz"]) for r in rows]
    g = [float(r["gamma"]) for r in rows]
    m = [float(r["multiplicity"]) for r in rows]
    fig, ax = plt.subplots(figsize=(6, 3.6))
    ax.scatter(f, g, s=[4 + 2 * x for x in m], color="#1a2332", alpha=0.5, lw=0)
    lim = np.percentile(np.abs(g), 99) * 1.2
    ax.set_ylim(-lim, lim)
    ax.axhline(0, color="#c9c4b8", lw=0.6)
    ax.set_xlabel("Frequency (THz)")
    ax.set_ylabel("γ")
    ax.set_title("γ on the q-point mesh")
    ax.grid(color="#e5e1d8", lw=0.5)
    return png(fig)


def build(gruneisen: Path, volumes: Path, modes: Path, summary: Path, out: Path) -> None:
    from monty.serialization import loadfn

    doc = loadfn(gruneisen / "gruneisen_doc.json")
    vrows = list(csv.DictReader(volumes.open()))
    mrows = list(csv.DictReader(modes.open()))
    info = json.loads(summary.read_text())
    table = "".join(f"<tr><th>{html.escape(k)}</th><td>{html.escape(str(v))}</td></tr>" for k, v in info.items())
    vhead = "".join(f"<th>{html.escape(k)}</th>" for k in vrows[0])
    vbody = "".join("<tr>" + "".join(f"<td>{html.escape(v)}</td>" for v in r.values()) + "</tr>" for r in vrows)
    rms = info["average_gruneisen"]
    rms = "n/a" if rms is None else f"{rms:.3f}"
    imag = "imaginary modes present" if any(info["imaginary_modes"].values()) else "no imaginary modes"
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Grüneisen report</title>
<style>
:root {{ --bg:#faf9f6; --fg:#0f1419; --grid:#c9c4b8; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#0f1419; --fg:#faf9f6; --grid:#3a4556; }} img {{ background:#faf9f6; }} }}
body {{ background:var(--bg); color:var(--fg); font:15px/1.5 system-ui,sans-serif; max-width:960px; margin:2rem auto; padding:0 16px; }}
table {{ border-collapse:collapse; width:100%; margin:1rem 0; }} th,td {{ text-align:left; padding:4px 8px; border-bottom:1px solid var(--grid); }}
th {{ font-weight:500; }} img {{ max-width:100%; height:auto; }} .big {{ font-size:1.4rem; font-weight:600; }}
.wrap {{ overflow-x:auto; }}
</style></head><body>
<h1>Grüneisen parameters: {html.escape(info["formula"])} with {html.escape(info["force_field"])}</h1>
<p><span class="big">γ = {info["mean_gruneisen_300K"]:.3f}</span> C_v-weighted mean at 300 K,
RMS γ (C_v-weighted, at Θ_D) {rms}, {imag}.
Volumes ±{100 * info["perc_vol"]:g} %, supercell of {info["supercell_atoms"]} atoms.</p>
{bands_plot(doc)}
{mesh_plot(mrows)}
<h2>Volumes</h2>
<div class="wrap"><table><tr>{vhead}</tr>{vbody}</table></div>
<h2>Summary</h2>
<table>{table}</table>
</body></html>"""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)


def _selftest() -> None:
    """Build a report from the Cu/EMT fixture of gruneisen.py."""
    sys.path.insert(0, str(Path(__file__).parent))
    import gruneisen as gr

    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        gr.gruneisen(gr.emt_fixture(d))
        build(d / "gruneisen", d / "volumes.csv", d / "modes.csv", d / "summary.json", d / "report.html")
        page = (d / "report.html").read_text()
        imgs = page.count("data:image/png;base64,")
        assert imgs == 2, imgs
        for chunk in page.split("data:image/png;base64,")[1:]:
            assert base64.b64decode(chunk.split('"')[0])[:8] == b"\x89PNG\r\n\x1a\n"
        assert "Grüneisen parameters: Cu with EMT" in page and "no imaginary modes" in page, page[:800]
        assert page.count("<tr><td>") == 3, page.count("<tr><td>")
    print("report.py selftest: OK")


def main() -> None:
    p = argparse.ArgumentParser(description="Build the Grüneisen report.")
    p.add_argument("--gruneisen", type=Path)
    p.add_argument("--volumes", type=Path)
    p.add_argument("--modes", type=Path)
    p.add_argument("--summary", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--selftest", action="store_true")
    a = p.parse_args()
    if a.selftest:
        _selftest()
        return
    if not (a.gruneisen and a.volumes and a.modes and a.summary and a.out):
        p.error("--gruneisen, --volumes, --modes, --summary and --out are required")
    build(a.gruneisen, a.volumes, a.modes, a.summary, a.out)
    print(f"report.py: wrote {a.out}")


if __name__ == "__main__":
    main()

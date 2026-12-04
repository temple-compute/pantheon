"""W-62 report: phonon band structure, DOS and F/S/Cv vs T in one HTML page.

Reads the postprocess outputs (phonopy/phonon_doc.json, thermal.csv,
summary.json) and writes a self-contained report.html with base64 PNG plots.

Usage:
    report.py --phonopy phonopy/ --thermal thermal.csv --summary summary.json --out report.html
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

warnings.filterwarnings("ignore")

TABLE_T = (0, 100, 300, 500, 1000)


def png(fig) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    return f'<img alt="" src="data:image/png;base64,{base64.b64encode(buf.getvalue()).decode()}">'


def bands_dos_plot(doc) -> str:
    from pymatgen.phonon.plotter import PhononBSPlotter

    data = PhononBSPlotter(doc.phonon_bandstructure).bs_plot_data()
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9, 4), sharey=True, gridspec_kw={"width_ratios": [3, 1], "wspace": 0.05})
    for dist, freqs in zip(data["distances"], data["frequency"], strict=True):
        for band in freqs:
            ax.plot(dist, band, color="#b07d48", lw=1.2)
    ticks = data["ticks"]
    for x in ticks["distance"]:
        ax.axvline(x, color="#c9c4b8", lw=0.6)
    ax.axhline(0, color="#1a2332", lw=0.6)
    ax.set_xticks(ticks["distance"], [lbl.replace("GAMMA", "Γ").replace("$\\Gamma$", "Γ") for lbl in ticks["label"]])
    ax.set_xlim(ticks["distance"][0], ticks["distance"][-1])
    ax.set_ylabel("Frequency (THz)")
    ax.set_title("Band structure")
    dos = doc.phonon_dos
    ax2.plot(dos.densities, dos.frequencies, color="#1a2332", lw=1.2)
    ax2.set_xlabel("DOS")
    ax2.set_xticks([])
    ax2.set_title("DOS")
    return png(fig)


def thermal_plot(rows: list[dict]) -> str:
    t = [float(r["T_K"]) for r in rows]
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.2))
    for ax, (key, label) in zip(axes, [("F_kJ_mol", "F (kJ/mol)"), ("S_J_K_mol", "S (J/K/mol)"),
                                       ("Cv_J_K_mol", "Cv (J/K/mol)")], strict=True):
        ax.plot(t, [float(r[key]) for r in rows], color="#b07d48", lw=1.5)
        ax.set_xlabel("T (K)")
        ax.set_title(label)
        ax.grid(color="#e5e1d8", lw=0.5)
    fig.tight_layout()
    return png(fig)


def build(phonopy: Path, thermal: Path, summary: Path, out: Path) -> None:
    from monty.serialization import loadfn

    doc = loadfn(phonopy / "phonon_doc.json")
    rows = list(csv.DictReader(thermal.open()))
    info = json.loads(summary.read_text())
    table = "".join(f"<tr><th>{html.escape(k)}</th><td>{html.escape(str(v))}</td></tr>" for k, v in info.items())
    pick = [r for r in rows if float(r["T_K"]) in TABLE_T]
    trows = "".join("<tr>" + "".join(f"<td>{html.escape(v)}</td>" for v in r.values()) + "</tr>" for r in pick)
    thead = "".join(f"<th>{html.escape(k)}</th>" for k in rows[0])
    imag = "imaginary modes present" if info["has_imaginary_modes"] else "no imaginary modes"
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Phonons report</title>
<style>
:root {{ --bg:#faf9f6; --fg:#0f1419; --grid:#c9c4b8; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#0f1419; --fg:#faf9f6; --grid:#3a4556; }} img {{ background:#faf9f6; }} }}
body {{ background:var(--bg); color:var(--fg); font:15px/1.5 system-ui,sans-serif; max-width:960px; margin:2rem auto; padding:0 16px; }}
table {{ border-collapse:collapse; width:100%; margin:1rem 0; }} th,td {{ text-align:left; padding:4px 8px; border-bottom:1px solid var(--grid); }}
th {{ font-weight:500; }} img {{ max-width:100%; height:auto; }} .big {{ font-size:1.4rem; font-weight:600; }}
</style></head><body>
<h1>Phonons: {html.escape(info["formula"])} with {html.escape(info["force_field"])}</h1>
<p><span class="big">{info["max_frequency_THz"]:.2f} THz</span> highest mode, {imag}.
Supercell of {info["supercell_atoms"]} atoms, {info["n_displacements"]} displacements.</p>
{bands_dos_plot(doc)}
<h2>Thermal properties per formula unit</h2>
{thermal_plot(rows)}
<table><tr>{thead}</tr>{trows}</table>
<h2>Summary</h2>
<table>{table}</table>
</body></html>"""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)


def _selftest() -> None:
    """Build a report from the Cu/EMT fixture of phonons.py."""
    sys.path.insert(0, str(Path(__file__).parent))
    import phonons

    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        phonons.postprocess(phonons.emt_fixture(d))
        build(d / "phonopy", d / "thermal.csv", d / "summary.json", d / "report.html")
        page = (d / "report.html").read_text()
        imgs = page.count("data:image/png;base64,")
        assert imgs == 2, imgs
        for chunk in page.split("data:image/png;base64,")[1:]:
            assert base64.b64decode(chunk.split('"')[0])[:8] == b"\x89PNG\r\n\x1a\n"
        assert "Phonons: Cu with EMT" in page and "no imaginary modes" in page, page[:600]
        assert page.count("<tr><td>") == len(TABLE_T), page.count("<tr><td>")
    print("report.py selftest: OK")


def main() -> None:
    p = argparse.ArgumentParser(description="Build the phonons report.")
    p.add_argument("--phonopy", type=Path)
    p.add_argument("--thermal", type=Path)
    p.add_argument("--summary", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--selftest", action="store_true")
    a = p.parse_args()
    if a.selftest:
        _selftest()
        return
    if not (a.phonopy and a.thermal and a.summary and a.out):
        p.error("--phonopy, --thermal, --summary and --out are required")
    build(a.phonopy, a.thermal, a.summary, a.out)
    print(f"report.py: wrote {a.out}")


if __name__ == "__main__":
    main()

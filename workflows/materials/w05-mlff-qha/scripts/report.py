"""W-64 report: F(V, T), thermal expansion, G(T), B(T), Cp(T) in one HTML page.

Reads the qha outputs (qha_files/qha_doc.json, qha.csv, summary.json) and the
per-volume phonon table, and writes a self-contained report.html with base64
PNG plots.

Usage:
    report.py --qha qha_files/ --table qha.csv --summary summary.json --volumes phonon_volumes.csv --out report.html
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

TABLE_T = (0, 100, 200, 300, 500, 800)
PLOTS = [("V_A3_per_fu", "V (Å³ per f.u.)"), ("alphaV_1e-6_per_K", "Volumetric α (10⁻⁶ K⁻¹)"), ("B_GPa", "B (GPa)"),
         ("Cp_J_K_mol", "Cp (J/K/mol)"), ("G_eV_per_fu", "G (eV per f.u.)"), ("gamma", "γ")]


def png(fig) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    return f'<img alt="" src="data:image/png;base64,{base64.b64encode(buf.getvalue()).decode()}">'


def helmholtz_plot(doc) -> str:
    """F(V) per temperature (every 100 K) and the minimum at each T."""
    fig, ax = plt.subplots(figsize=(7, 4))
    temps = list(doc.temperatures)
    picks = [i for i, t in enumerate(temps) if t % 100 == 0 and i < len(doc.volume_temperature)]
    cmap = plt.get_cmap("copper")
    for k, i in enumerate(picks):
        ax.plot(doc.volumes, doc.helmholtz_volume[i], "o-", ms=3, lw=1, color=cmap(k / max(len(picks) - 1, 1)),
                label=f"{temps[i]:.0f} K" if k in (0, len(picks) - 1) else None)
    ax.plot([doc.volume_temperature[i] for i in picks], [doc.gibbs_temperature[i] for i in picks],
            "x-", color="#1a2332", lw=1, label="minimum")
    ax.set_xlabel("V (Å³ per f.u.)")
    ax.set_ylabel("F (eV per f.u.)")
    ax.set_title("Free energy against volume")
    ax.grid(color="#e5e1d8", lw=0.5)
    ax.legend(frameon=False)
    return png(fig)


def temperature_plot(rows: list[dict]) -> str:
    t = [float(r["T_K"]) for r in rows]
    fig, axes = plt.subplots(2, 3, figsize=(10, 5.6))
    for ax, (key, label) in zip(axes.flat, PLOTS, strict=True):
        ax.plot(t, [float(r[key]) for r in rows], color="#b07d48", lw=1.5)
        ax.set_xlabel("T (K)")
        ax.set_title(label)
        ax.grid(color="#e5e1d8", lw=0.5)
    axes.flat[1].axhline(0, color="#1a2332", lw=0.6)
    fig.tight_layout()
    return png(fig)


def table(rows: list[dict]) -> str:
    head = "".join(f"<th>{html.escape(k)}</th>" for k in rows[0])
    body = "".join("<tr>" + "".join(f"<td>{html.escape(v)}</td>" for v in r.values()) + "</tr>" for r in rows)
    return f"<table><tr>{head}</tr>{body}</table>"


def build(qha: Path, qha_table: Path, summary: Path, volumes: Path, out: Path) -> None:
    from monty.serialization import loadfn

    doc = loadfn(qha / "qha_doc.json")
    rows = list(csv.DictReader(qha_table.open()))
    vols = list(csv.DictReader(volumes.open()))
    info = json.loads(summary.read_text())
    facts = "".join(f"<tr><th>{html.escape(k)}</th><td>{html.escape(str(v))}</td></tr>" for k, v in info.items())
    pick = [r for r in rows if float(r["T_K"]) in TABLE_T]
    alpha = info.get("alphaV_1e-6_per_K_300K")
    lead = (f'<span class="big">αV = {alpha:.2f} × 10⁻⁶ K⁻¹</span> at 300 K, '
            f'B = {info["B_GPa_300K"]:.1f} GPa' if alpha is not None else "")
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>QHA report</title>
<style>
:root {{ --bg:#faf9f6; --fg:#0f1419; --grid:#c9c4b8; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#0f1419; --fg:#faf9f6; --grid:#3a4556; }} img {{ background:#faf9f6; }} }}
body {{ background:var(--bg); color:var(--fg); font:15px/1.5 system-ui,sans-serif; max-width:960px; margin:2rem auto; padding:0 16px; }}
table {{ border-collapse:collapse; width:100%; margin:1rem 0; display:block; overflow-x:auto; }}
th,td {{ text-align:left; padding:4px 8px; border-bottom:1px solid var(--grid); }}
th {{ font-weight:500; }} img {{ max-width:100%; height:auto; }} .big {{ font-size:1.4rem; font-weight:600; }}
</style></head><body>
<h1>QHA: {html.escape(info["formula"])} with {html.escape(info["force_field"])}</h1>
<p>{lead}. {len(info["volumes_in_fit"])} of {info["n_volumes"]} volumes in the {html.escape(info["eos"])} fit.</p>
{helmholtz_plot(doc)}
<h2>Thermal properties</h2>
{temperature_plot(rows)}
{table(pick)}
<h2>Volumes</h2>
{table(vols)}
<h2>Summary</h2>
<table>{facts}</table>
</body></html>"""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)


def _selftest() -> None:
    """Build a report from the Cu/EMT fixture of qha.py."""
    sys.path.insert(0, str(Path(__file__).parent))
    import qha

    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        qha.qha(qha.emt_fixture(d))
        build(d / "qha", d / "qha.csv", d / "summary.json", d / "phonon_volumes.csv", d / "report.html")
        page = (d / "report.html").read_text()
        imgs = page.count("data:image/png;base64,")
        assert imgs == 2, imgs
        for chunk in page.split("data:image/png;base64,")[1:]:
            assert base64.b64decode(chunk.split('"')[0])[:8] == b"\x89PNG\r\n\x1a\n"
        assert "QHA: Cu with EMT" in page and "7 of 7 volumes" in page, page[:800]
        assert page.count("<tr><td>") == len(TABLE_T) + 7, page.count("<tr><td>")
    print("report.py selftest: OK")


def main() -> None:
    p = argparse.ArgumentParser(description="Build the QHA report.")
    p.add_argument("--qha", type=Path)
    p.add_argument("--table", type=Path)
    p.add_argument("--summary", type=Path)
    p.add_argument("--volumes", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--selftest", action="store_true")
    a = p.parse_args()
    if a.selftest:
        _selftest()
        return
    if not (a.qha and a.table and a.summary and a.volumes and a.out):
        p.error("--qha, --table, --summary, --volumes and --out are required")
    build(a.qha, a.table, a.summary, a.volumes, a.out)
    print(f"report.py: wrote {a.out}")


if __name__ == "__main__":
    main()

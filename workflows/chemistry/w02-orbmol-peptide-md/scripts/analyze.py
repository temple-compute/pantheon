#!/usr/bin/env python3
"""
Stage 4 (analyze): fold metrics for the peptide and one HTML report.

For every trajectory frame, on the peptide (the first atoms of each frame, in
protein.pdb order) against the input structure (protein.pdb):
  - Cα RMSD after a Kabsch fit; the peptide counts as folded below 2 Å,
  - mass-weighted radius of gyration of the heavy atoms,
  - Q, the fraction of native contacts (Best, Hummer & Eaton, PNAS 2013):
    heavy-atom pairs more than 3 residues apart and within 4.5 Å in the input,
    Q = mean 1 / (1 + exp(5 Å⁻¹ (r - 1.8 r0))).
Writes ``analysis.csv`` and ``report.html`` (summary, fold metrics,
temperature and energy).

Usage:
    analyze.py --traj trajectory.xyz --protein protein.pdb --thermo thermo.csv \
        --summary md_summary.json --csv analysis.csv --out report.html
    analyze.py --selftest
"""

import argparse
import csv
import html
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

FOLDED_A = 2.0  # Cα RMSD below which the peptide counts as folded
BETA, LAMBDA, CONTACT_A, MIN_SEP = 5.0, 1.8, 4.5, 3
W, H, PAD = 640, 220, 48


def whole(x: np.ndarray, cell, parent: np.ndarray) -> np.ndarray:
    """Undo periodic wrapping: place each atom at the nearest image of its
    parent, the closest earlier atom in the reference (a bonded neighbour)."""
    from ase.geometry import find_mic

    steps, _ = find_mic(x[1:] - x[parent[1:]], cell, pbc=True)
    out = x.copy()
    for k in range(1, len(x)):
        out[k] = out[parent[k]] + steps[k - 1]
    return out


def kabsch_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    """RMSD between point sets after optimal superposition."""
    a, b = a - a.mean(0), b - b.mean(0)
    u, s, vt = np.linalg.svd(a.T @ b)
    s[-1] *= np.sign(np.linalg.det(u @ vt))  # no reflections
    return float(np.sqrt(max(0.0, ((a**2).sum() + (b**2).sum() - 2 * s.sum()) / len(a))))


class FoldMetrics:
    """RMSD, Rg and Q of a peptide against its reference structure."""

    def __init__(self, ref):
        names = ref.arrays["atomtypes"]
        res = ref.arrays["residuenumbers"]
        self.n = len(ref)
        self.ca = np.flatnonzero(names == "CA")
        self.heavy = np.flatnonzero(ref.numbers > 1)
        self.mass = ref.get_masses()[self.heavy]
        x = ref.positions
        i, j = np.triu_indices(self.n, 1)
        keep = (ref.numbers[i] > 1) & (ref.numbers[j] > 1) & (np.abs(res[i] - res[j]) > MIN_SEP)
        i, j = i[keep], j[keep]
        r0 = np.linalg.norm(x[i] - x[j], axis=1)
        near = r0 < CONTACT_A
        self.i, self.j, self.r0 = i[near], j[near], r0[near]
        self.ref_ca = x[self.ca]
        d = np.linalg.norm(x[:, None] - x[None], axis=2) + np.triu(np.full((self.n, self.n), np.inf))
        self.parent = np.concatenate([[0], d[1:].argmin(1)])  # closest atom earlier in the file

    def __call__(self, x: np.ndarray) -> tuple[float, float, float]:
        rmsd = kabsch_rmsd(x[self.ca], self.ref_ca)
        h = x[self.heavy]
        com = (self.mass[:, None] * h).sum(0) / self.mass.sum()
        rg = float(np.sqrt((self.mass * ((h - com) ** 2).sum(1)).sum() / self.mass.sum()))
        r = np.linalg.norm(x[self.i] - x[self.j], axis=1)
        q = float(np.mean(1 / (1 + np.exp(BETA * (r - LAMBDA * self.r0))))) if len(r) else float("nan")
        return rmsd, rg, q


def analyse(traj: Path, protein: Path, timestep_ps: float) -> list[dict]:
    """One row of fold metrics per trajectory frame."""
    from ase.io import iread, read

    metrics = FoldMetrics(read(protein))
    rows = []
    for k, frame in enumerate(iread(traj, index=":", format="extxyz")):
        x = whole(frame.positions[: metrics.n], frame.cell, metrics.parent)
        rmsd, rg, q = metrics(x)
        rows.append({"frame": k, "time_ps": round(k * timestep_ps, 4), "rmsd_ca_A": round(rmsd, 3),
                     "rg_A": round(rg, 3), "q_native": round(q, 4)})
    return rows


def chart(title: str, unit: str, xs: list[float], series: dict[str, list[float]], hline: float | None = None) -> str:
    """A line chart of one or more series sharing the y axis."""
    allys = [y for ys in series.values() for y in ys] + ([hline] if hline is not None else [])
    lo, hi = min(allys), max(allys)
    span_y = (hi - lo) or 1.0
    span_x = (max(xs) - min(xs)) or 1.0
    sx = lambda x: PAD + (x - min(xs)) / span_x * (W - 2 * PAD)  # noqa: E731
    sy = lambda y: H - PAD - (y - lo) / span_y * (H - 2 * PAD)  # noqa: E731
    colors = ["var(--accent)", "var(--muted)"]
    lines = [f'<polyline fill="none" stroke="{c}" stroke-width="1.5" points="'
             + " ".join(f"{sx(x):.1f},{sy(y):.1f}" for x, y in zip(xs, ys, strict=True))
             + f'"><title>{html.escape(n)}</title></polyline>'
             for (n, ys), c in zip(series.items(), colors, strict=False)]
    if hline is not None:
        lines.append(f'<line x1="{PAD}" x2="{W - PAD}" y1="{sy(hline):.1f}" y2="{sy(hline):.1f}" '
                     f'stroke="var(--grid)" stroke-dasharray="4 4"/>')
    legend = " · ".join(f'<span style="color:{c}">■</span> {html.escape(n)}'
                        for n, c in zip(series, colors, strict=False))
    return f"""<figure><figcaption>{html.escape(title)} <small>({legend})</small></figcaption>
<svg viewBox="0 0 {W} {H}" role="img" aria-label="{html.escape(title)}">
<line x1="{PAD}" y1="{H - PAD}" x2="{W - PAD}" y2="{H - PAD}" stroke="var(--grid)"/>
<line x1="{PAD}" y1="{PAD}" x2="{PAD}" y2="{H - PAD}" stroke="var(--grid)"/>
<text x="{PAD - 6}" y="{PAD + 4}" text-anchor="end">{hi:.4g}</text>
<text x="{PAD - 6}" y="{H - PAD}" text-anchor="end">{lo:.4g}</text>
<text x="{PAD - 6}" y="{PAD - 14}" text-anchor="start">{html.escape(unit)}</text>
<text x="{PAD}" y="{H - PAD + 16}" text-anchor="middle">{min(xs):.3g}</text>
<text x="{W - PAD}" y="{H - PAD + 16}" text-anchor="middle">{max(xs):.3g} ps</text>
{''.join(lines)}
</svg></figure>"""


def report(rows: list[dict], thermo: Path, summary: Path, out: Path) -> None:
    """Write the HTML report from the fold metrics, thermo table and summary."""
    info = json.loads(summary.read_text())
    th = list(csv.DictReader(thermo.open()))
    t = [r["time_ps"] for r in rows]
    last = rows[-1]
    folded = sum(r["rmsd_ca_A"] < FOLDED_A for r in rows) / len(rows)
    tt = [float(r["time_ps"]) for r in th]
    e0 = float(th[0]["epot_eV"])  # absolute energies (~1e6 eV) hide every visible digit
    table = "".join(f"<tr><th>{html.escape(k.replace('_', ' '))}</th><td>{html.escape(str(v))}</td></tr>"
                    for k, v in info.items())
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>OrbMol peptide MD report</title>
<style>
:root {{ --bg:#faf9f6; --fg:#0f1419; --accent:#b07d48; --muted:#1a2332; --grid:#c9c4b8; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#0f1419; --fg:#faf9f6; --accent:#d4a574; --muted:#8fa3bf; --grid:#3a4556; }} }}
body {{ background:var(--bg); color:var(--fg); font:15px/1.5 system-ui,sans-serif; max-width:720px; margin:2rem auto; padding:0 16px; }}
table {{ border-collapse:collapse; width:100%; }} th,td {{ text-align:left; padding:4px 8px; border-bottom:1px solid var(--grid); }}
th {{ font-weight:500; width:40%; }} svg {{ width:100%; height:auto; }} svg text {{ fill:var(--fg); font-size:11px; }}
figure {{ margin:1.5rem 0; }} figcaption {{ font-weight:500; }} .big {{ font-size:1.6rem; font-weight:600; }}
</style></head><body>
<h1>OrbMol peptide MD</h1>
<p><span class="big">Cα RMSD {last["rmsd_ca_A"]:.2f} Å</span> at {last["time_ps"]:.3g} ps;
folded (&lt; {FOLDED_A:g} Å) in {folded:.0%} of {len(rows)} frames. Q {last["q_native"]:.2f}, Rg {last["rg_A"]:.2f} Å.</p>
<p>{float(info.get("ns_per_day", 0)):.3g} ns/day on {html.escape(str(info.get("device")))}, {info.get("atoms")} atoms.</p>
<table>{table}</table>
{chart("Cα RMSD to the input structure", "Å", t, {"RMSD": [r["rmsd_ca_A"] for r in rows]}, hline=FOLDED_A)}
{chart("Fraction of native contacts", "Q", t, {"Q": [r["q_native"] for r in rows]})}
{chart("Radius of gyration (heavy atoms)", "Å", t, {"Rg": [r["rg_A"] for r in rows]})}
{chart("Temperature", "K", tt, {"T": [float(r["temperature_K"]) for r in th]})}
{chart("Energy relative to the first frame's E potential", "eV", tt, {"E total": [float(r["etot_eV"]) - e0 for r in th], "E potential": [float(r["epot_eV"]) - e0 for r in th]})}
</body></html>"""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)


def run(args: argparse.Namespace) -> None:
    info = json.loads(args.summary.read_text())
    th = list(csv.DictReader(args.thermo.open()))
    # Frames and thermo rows are written together, so frame k is thermo row k.
    dt = float(th[1]["time_ps"]) - float(th[0]["time_ps"]) if len(th) > 1 else info.get("simulated_ps", 0)
    rows = analyse(args.traj, args.protein, dt)
    if not rows:
        raise ValueError(f"{args.traj} has no frames")
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    with args.csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    report(rows, args.thermo, args.summary, args.out)
    print(f"analyze.py: {len(rows)} frames, final Cα RMSD {rows[-1]['rmsd_ca_A']} Å, Q {rows[-1]['q_native']}")


def _selftest() -> None:
    """Native, rigidly moved and wrapped copies of a peptide; a full run."""
    from ase.io import read

    example = Path(__file__).resolve().parents[1] / "examples/5awl.pdb"
    ref = read(example)  # heavy atoms only; enough for the metrics
    ref = ref[[n.strip() != "HOH" for n in ref.arrays["residuenames"]]]
    m = FoldMetrics(ref)
    assert len(m.ca) == 10 and len(m.i) > 5, (len(m.ca), len(m.i))
    rmsd, rg, q = m(ref.positions)
    assert rmsd < 1e-6 and q > 0.99 and 4 < rg < 10, (rmsd, rg, q)
    c, s = np.cos(0.7), np.sin(0.7)
    moved = ref.positions @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]) + [3.0, -7.0, 11.0]
    r2, rg2, q2 = m(moved)
    assert r2 < 1e-6 and abs(rg2 - rg) < 1e-9 and abs(q2 - q) < 1e-9, (r2, rg2, q2)
    stretched = ref.positions * 2.5  # every native pair beyond 1.8 r0
    assert m(stretched)[0] > FOLDED_A and m(stretched)[2] < 0.5, m(stretched)
    # Wrapping atoms into a small box splits the peptide; whole() repairs it.
    cell = np.diag([12.0, 12.0, 12.0])
    wrapped = moved % 12.0
    assert m(wrapped)[0] > FOLDED_A and m(whole(wrapped, cell, m.parent))[0] < 1e-6

    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        ref.write(d / "p.pdb")
        frames = ref.copy()
        frames.cell, frames.pbc = cell, True
        for k, x in enumerate((ref.positions, wrapped, stretched)):
            frames.positions = x
            frames.write(d / "t.xyz", format="extxyz", append=k > 0)
        (d / "thermo.csv").write_text("step,time_ps,epot_eV,ekin_eV,etot_eV,temperature_K\n"
                                      "0,0.0,-10.0,1.0,-9.0,330.0\n200,0.1,-10.2,1.1,-9.1,350.0\n"
                                      "400,0.2,-10.1,1.0,-9.1,340.0\n")
        (d / "s.json").write_text(json.dumps({"ns_per_day": 0.5, "atoms": 2457, "device": "cpu"}))
        args = argparse.Namespace(traj=d / "t.xyz", protein=d / "p.pdb", thermo=d / "thermo.csv",
                                  summary=d / "s.json", csv=d / "a.csv", out=d / "r.html")
        run(args)
        rows = list(csv.DictReader(args.csv.open()))
        assert [r["time_ps"] for r in rows] == ["0.0", "0.1", "0.2"], rows
        assert float(rows[1]["rmsd_ca_A"]) < 1e-3 and float(rows[2]["rmsd_ca_A"]) > FOLDED_A, rows
        page = args.out.read_text()
        assert "folded (&lt; 2 Å) in 67% of 3 frames" in page, page[:2000]
        assert page.count("<polyline") == 6, page.count("<polyline")
    print("analyze.py selftest: OK")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Fold metrics and the report for an OrbMol peptide run.")
    for name in ("traj", "protein", "thermo", "summary", "csv", "out"):
        parser.add_argument(f"--{name}", type=Path)
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args(argv)
    if args.selftest:
        _selftest()
        return 0
    missing = [k for k in ("traj", "protein", "thermo", "summary", "csv", "out") if getattr(args, k) is None]
    if missing:
        parser.error("missing: " + ", ".join(f"--{k}" for k in missing))
    run(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())

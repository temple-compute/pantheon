"""Vibrational spectra batch steps: read one Raman or IR file, then summarise every file.

The reader is chosen from the file's first bytes, never from its extension
(`.spc` is also used by Bruker EPR and EDAX EDS files, OPUS files end in .0, .1 ...):
Renishaw WiRE `.wdf` (renishawWiRE, single spectra), Thermo OMNIC `.spa`, Galactic
`.spc` and Bruker OPUS (spectrochempy) and JCAMP-DX (jcamp). Transmittance becomes
absorbance (A = -log10 T). The baseline is pybaselines arPLS (asymmetrically
reweighted penalized least squares) with a smoothness lam; peaks come from scipy find_peaks on the
baseline-corrected spectrum with a minimum prominence in % of its maximum, with
FWHM from the half-height crossings. Each file gives one CSV, a peak table, a
figure and a JSON summary.

Usage:
    vib.py analyse --file FILE --out DIR [--baseline-lam 1e6] [--min-prominence-pct 5]
                   [--max-peaks 20] [--style nature]
    vib.py summary --results DIR --out-csv FILE --out-figure FILE [--style nature]
    vib.py --selftest
"""

import argparse
import csv
import json
import re
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from praxis.core.utils import apply_style
from pybaselines import Baseline
from scipy.signal import find_peaks, peak_widths

warnings.filterwarnings("ignore", category=UserWarning)
LOW_T = 0.01  # transmittance below 1 %: absorbance is noise-limited
SATURATED_A = 2.0  # absorbance above 2 (T < 1 %): band tops are noise
EDGE_CM = 50.0  # peaks this close to either end of the spectrum sit where the baseline is least constrained
RAMAN_BROAD_CM = 200.0  # Raman "peaks" broader than this are fluorescence or baseline residue


def sniff(path: Path) -> str:
    head = path.read_bytes()[:64]
    if head.startswith(b"WDF1"):
        return "wdf"
    if head.startswith(b"Spectral Data File"):
        return "spa"
    if head.startswith(b"\x0a\x0a\xfe\xfe"):
        return "opus"
    if len(head) > 2 and head[1] in (0x4B, 0x4D):  # Galactic SPC: new (LSB) or old format version byte
        return "spc"
    if head.lstrip().startswith(b"##"):
        return "jcamp"
    raise ValueError(f"{path.name}: not a WDF, SPA, Galactic SPC, OPUS or JCAMP-DX file (first bytes {head[:8]!r})")


def read(path: Path):
    """Return x (cm-1, ascending), y, y-unit label, technique and reader metadata."""
    kind = sniff(path)
    meta = {"format": kind}
    if kind == "wdf":
        from renishawWiRE import WDFReader

        r = WDFReader(str(path))
        mtype = getattr(r.measurement_type, "name", str(r.measurement_type))
        if mtype != "Single" or np.asarray(r.spectra).ndim != 1:
            raise ValueError(f"{path.name}: WDF {mtype} measurement with {r.count} spectra; export one spectrum per file")
        x, y = np.asarray(r.xdata, float), np.asarray(r.spectra, float)
        meta.update(reader="renishawWiRE", laser_nm=round(float(r.laser_length), 2), accumulations=int(r.accumulation_count),
                    x_unit=str(r.xlist_unit))
        unit, technique = "counts", "Raman"
    elif kind == "jcamp":
        import jcamp

        d = jcamp.readfile(str(path))
        if "x" not in d or "y" not in d:
            raise ValueError(f"{path.name}: JCAMP-DX without an XYDATA block (linked or NTUPLES files are not read)")
        x, y = np.asarray(d["x"], float), np.asarray(d["y"], float)
        unit = str(d.get("yunits", "")).strip()
        dtype = str(d.get("data type", "")).upper()
        technique = "Raman" if "RAMAN" in dtype else "IR"
        meta.update(reader="jcamp", jcamp_version=str(d.get("jcamp-dx", "")), data_type=dtype, x_unit=str(d.get("xunits", "")))
        if not re.search(r"1/CM|CM-1|CM\^-1", str(d.get("xunits", "")).upper()):
            raise ValueError(f"{path.name}: JCAMP x units '{d.get('xunits')}' are not wavenumbers")
    else:
        import spectrochempy as scp

        reader = {"spa": scp.read_omnic, "spc": scp.read_spc, "opus": scp.read_opus}[kind]
        ds = reader(str(path))
        if ds.shape[0] != 1:
            raise ValueError(f"{path.name}: {ds.shape[0]} spectra in one file; export one spectrum per file")
        x, y = np.asarray(ds.x.data, float), np.asarray(ds.data[0], float)
        unit = f"{ds.title} ({ds.units})" if ds.units is not None else str(ds.title)
        technique = "IR"
        meta.update(reader=f"spectrochempy {scp.version}" if hasattr(scp, "version") else "spectrochempy", x_unit=str(ds.x.units))
    o = np.argsort(x)
    x, y = x[o], y[o]
    keep = np.isfinite(x) & np.isfinite(y)
    return x[keep], y[keep], unit, technique, meta


def to_absorbance(y: np.ndarray, unit: str):
    """Absorbance from transmittance in % or fraction; other units pass unchanged."""
    if not re.search(r"transmit|%t\b|^%$|\(%\)", unit.lower()):
        return y, unit, None
    t = y / 100 if np.nanmax(y) > 1.5 else y
    low = float(np.mean(t < LOW_T))
    return -np.log10(np.clip(t, 1e-6, None)), "absorbance (from transmittance)", low


def baseline(x: np.ndarray, y: np.ndarray, lam: float):
    if lam <= 0:
        return np.zeros_like(y), "none"
    bl, _ = Baseline(x).arpls(y, lam=lam)
    return bl, f"pybaselines arPLS, lam {lam:g}, diff_order 2, max_iter 50, tol 1e-3"


def peaks(x: np.ndarray, y: np.ndarray, min_pct: float, max_peaks: int, edge_cm: float = 0.0, broad_cm: float = 0.0, saturated=None):
    top = float(np.max(y))
    if top <= 0:
        return []
    idx, props = find_peaks(y, prominence=min_pct / 100 * top, distance=2)
    if not idx.size:
        return []
    order = np.argsort(props["prominences"])[::-1][:max_peaks]
    idx, prom = idx[order], props["prominences"][order]
    w, _, li, ri = peak_widths(y, idx, rel_height=0.5)
    out = []
    for i, p, wpts, a, b in zip(idx, prom, w, li, ri):
        pos = float(x[i])
        if 0 < i < x.size - 1:
            y0, y1, y2 = y[i - 1 : i + 2]
            den = y0 - 2 * y1 + y2
            if den < 0:
                pos += 0.5 * (y0 - y2) / den * (x[i + 1] - x[i])
        fwhm = float(np.interp(b, np.arange(x.size), x) - np.interp(a, np.arange(x.size), x))
        flag = "narrower than 2 points: spike (cosmic ray) or undersampled" if wpts < 2 else ""
        if min(pos - x[0], x[-1] - pos) < edge_cm:
            flag = "; ".join(filter(None, [flag, "at the spectrum edge: baseline least reliable"]))
        if broad_cm and fwhm > broad_cm:
            flag = "; ".join(filter(None, [flag, f"broader than {broad_cm:g} cm-1: fluorescence or baseline residue"]))
        if saturated is not None and saturated[i]:
            flag = "; ".join(filter(None, [flag, "absorbance above 2: saturated band"]))
        out.append({"position_cm-1": round(pos, 2), "height": float(f"{y[i]:.5g}"), "prominence": float(f"{p:.5g}"),
                    "fwhm_cm-1": round(fwhm, 2), "fwhm_points": round(float(wpts), 1), "flag": flag})
    return sorted(out, key=lambda r: r["position_cm-1"])


def analyse(path: Path, out: Path, lam: float, min_pct: float, max_peaks: int, style: str):
    out.mkdir(parents=True, exist_ok=True)
    x, y_raw, unit, technique, meta = read(path)
    flags = []
    y, yunit, low = to_absorbance(y_raw, unit)
    if low:
        flags.append(f"{100 * low:.1f} % of points below 1 % transmittance: absorbance there is noise-limited")
    step = np.diff(x)
    if step.max() > 1.5 * np.median(step):
        flags.append("uneven point spacing: the baseline window in points follows the median spacing")
    saturated = None
    if "absorb" in yunit.lower():
        saturated = y > SATURATED_A
        if saturated.any():
            flags.append(f"absorbance above {SATURATED_A:g} at {100 * saturated.mean():.1f} % of points: saturated bands; "
                         "positions and heights there are unreliable (thinner sample or ATR)")
    bl, bl_note = baseline(x, y, lam)
    corr = y - bl
    table = peaks(x, corr, min_pct, max_peaks, edge_cm=EDGE_CM, broad_cm=RAMAN_BROAD_CM if technique == "Raman" else 0.0,
                  saturated=saturated)
    if any("spike" in p["flag"] for p in table):
        flags.append("narrow spikes in the peak table: check for cosmic rays before using them")
    if not table:
        flags.append("no peak above the prominence threshold")

    stem = path.name
    with (out / "spectrum.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["wavenumber_cm-1", f"y_raw ({unit})", f"y ({yunit})", "baseline", "corrected"])
        w.writerows(zip(np.round(x, 4), y_raw, np.round(y, 6), np.round(bl, 6), np.round(corr, 6)))
    with (out / "peaks.csv").open("w", newline="") as fh:
        fields = ["position_cm-1", "height", "prominence", "fwhm_cm-1", "fwhm_points", "flag"]
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(table)

    apply_style(style)
    fig, (a1, a2) = plt.subplots(2, 1, sharex=True, figsize=(plt.rcParams["figure.figsize"][0], plt.rcParams["figure.figsize"][1] * 1.4))
    a1.plot(x, y, lw=0.7, color="black", label=yunit)
    a1.plot(x, bl, lw=0.7, color="C1", label="baseline")
    a1.legend(frameon=False, fontsize="x-small")
    a1.set_ylabel(yunit.split(" (")[0])
    a2.plot(x, corr, lw=0.7, color="C0")
    for p in table:
        a2.annotate(f"{p['position_cm-1']:.0f}", (p["position_cm-1"], p["height"]), fontsize=5, rotation=90,
                    ha="center", va="bottom", xytext=(0, 2), textcoords="offset points")
    a2.set_ylabel("corrected")
    a2.set_xlabel("Raman shift (cm$^{-1}$)" if technique == "Raman" else "Wavenumber (cm$^{-1}$)")
    if technique == "IR":
        a2.set_xlim(x.max(), x.min())
    a1.set_title(f"{stem}", fontsize="small")
    fig.tight_layout()
    fig.savefig(out / "spectrum.png", dpi=300)
    fig.savefig(out / "spectrum.svg")
    plt.close(fig)

    summary = {"file": stem, "technique": technique, **meta, "y_unit_in_file": unit, "y_analysed": yunit,
               "points": int(x.size), "x_min_cm-1": round(float(x.min()), 2), "x_max_cm-1": round(float(x.max()), 2),
               "median_step_cm-1": round(float(np.median(step)), 4), "baseline": bl_note,
               "peak_finder": f"scipy find_peaks, prominence >= {min_pct:g} % of the corrected maximum, at most {max_peaks} peaks",
               "peaks": len(table), "flags": flags}
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps({k: summary[k] for k in ("file", "format", "technique", "points", "y_analysed", "peaks", "flags")}))


def summary(results: Path, out_csv: Path, out_fig: Path, style: str):
    dirs = sorted(d for d in results.iterdir() if (d / "summary.json").exists())
    if not dirs:
        raise SystemExit(f"no per-file results under {results}")
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for d in dirs:
        s = json.loads((d / "summary.json").read_text())
        pk = list(csv.DictReader((d / "peaks.csv").open()))
        strongest = sorted(pk, key=lambda r: -float(r["prominence"]))[:6]
        rows.append({"file": s["file"], "format": s["format"], "technique": s["technique"], "points": s["points"],
                     "range_cm-1": f"{s['x_min_cm-1']:.0f}-{s['x_max_cm-1']:.0f}", "y_analysed": s["y_analysed"],
                     "laser_nm": s.get("laser_nm", ""), "peaks": s["peaks"],
                     "strongest_cm-1": " ".join(f"{float(r['position_cm-1']):.0f}" for r in strongest),
                     "baseline": s["baseline"], "flags": "; ".join(s["flags"])})
    with out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    apply_style(style)
    fig, ax = plt.subplots(figsize=(plt.rcParams["figure.figsize"][0], plt.rcParams["figure.figsize"][1] * 1.4))
    for k, d in enumerate(dirs):
        c = np.genfromtxt(d / "spectrum.csv", delimiter=",", skip_header=1, usecols=(0, 4))
        y = c[:, 1] / np.nanmax(c[:, 1])
        ax.plot(c[:, 0], y + 1.1 * k, lw=0.6, label=d.name)
    ax.set_xlim(ax.get_xlim()[::-1])
    ax.set_xlabel("Wavenumber / Raman shift (cm$^{-1}$)")
    ax.set_ylabel("Normalised, baseline-corrected (offset)")
    ax.set_yticks([])
    ax.legend(frameon=False, fontsize=4, loc="upper left", bbox_to_anchor=(1, 1))
    fig.tight_layout()
    fig.savefig(out_fig, dpi=300)
    plt.close(fig)
    print(f"{len(dirs)} files -> {out_csv}")


def selftest():
    x = np.linspace(400, 4000, 3601)
    band = np.exp(-0.5 * ((x - 1700) / 8) ** 2) + 0.5 * np.exp(-0.5 * ((x - 2900) / 12) ** 2)
    y = band + 0.3 + 1e-4 * (x - 400)
    bl, _ = baseline(x, y, 1e6)
    table = peaks(x, y - bl, 5, 10)
    pos = [p["position_cm-1"] for p in table]
    assert len(pos) == 2 and abs(pos[0] - 1700) < 0.5 and abs(pos[1] - 2900) < 0.5, pos
    assert abs(table[0]["fwhm_cm-1"] - 2.3548 * 8) < 1.0, table[0]
    a, u, low = to_absorbance(np.full(5, 10.0), "transmittance (%)")
    assert np.allclose(a, 1.0) and u.startswith("absorbance") and low == 0.0
    print("selftest ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    a = sub.add_parser("analyse")
    a.add_argument("--file", type=Path, required=True)
    a.add_argument("--out", type=Path, required=True)
    a.add_argument("--baseline-lam", type=float, default=1e6)
    a.add_argument("--min-prominence-pct", type=float, default=5.0)
    a.add_argument("--max-peaks", type=lambda v: int(float(v)), default=20)
    a.add_argument("--style", default="nature")
    s = sub.add_parser("summary")
    s.add_argument("--results", type=Path, required=True)
    s.add_argument("--out-csv", type=Path, required=True)
    s.add_argument("--out-figure", type=Path, required=True)
    s.add_argument("--style", default="nature")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        selftest()
    elif args.cmd == "analyse":
        analyse(args.file, args.out, args.baseline_lam, args.min_prominence_pct, args.max_peaks, args.style)
    elif args.cmd == "summary":
        summary(args.results, args.out_csv, args.out_figure, args.style)
    else:
        ap.error("give a command or --selftest")

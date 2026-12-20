"""XRD batch steps: analyse one scan, then summarise every scan.

Peaks come from praxis find_peaks_auto (positions only). praxis-sci 1.0.0
measures FWHM on the raw curve with a local window and underestimates it
(fixed upstream after 1.0.0), so each peak is refitted here as a Kα1/Kα2
pseudo-Voigt doublet (lmfit; shared FWHM and shape, Kα2 position from the
wavelength ratio, Kα2/Kα1 intensity from the file or 0.5), and the Kα1 FWHM
goes into praxis scherrer_size and williamson_hall.

Usage:
    xrd.py analyse --scan FILE --out DIR [--wavelength auto|<Å>] [--instrument-fwhm DEG]
                   [--k 0.9] [--min-height-pct 5] [--max-peaks 12] [--style nature]
    xrd.py summary --results DIR --out-csv FILE --out-figure FILE [--style nature]
    xrd.py --selftest
"""

import argparse
import csv
import json
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.signal import peak_widths
from lmfit import Model
from lmfit.lineshapes import pvoigt
from praxis.analysis.baseline import correct_baseline
from praxis.analysis.peaks import find_peaks_auto
from praxis.analysis.smoothing import smooth
from praxis.core.loader import load_data
from praxis.core.utils import apply_style
from praxis.techniques.xrd import XRDPeak, calc_d_spacing, scherrer_size, williamson_hall


# ---------------------------------------------------------------------------
# Readers. praxis-sci 1.0.0 `load_data` fails on real files of two XRD formats:
# - Bruker .brml: `_load_brml` reads the first *.xml member of the zip
#   (MeasurementContainer.xml), not Experiment*/RawData*.xml, and takes the
#   first two <Datum> columns as 2theta and counts. Real <Datum> rows are
#   time, flag, one column per scan axis (2Theta, Theta, ...), counts.
# - PANalytical .xrdml: `_load_xrdml` strips xmlns declarations but not the
#   xsi:* attributes that use them, so ElementTree raises "unbound prefix".
# Other formats go to praxis `load_data` unchanged.
# ---------------------------------------------------------------------------


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def load_brml(path: Path) -> tuple[pd.DataFrame, dict]:
    """2theta and counts from Experiment*/RawData*.xml; wavelengths if the file holds them."""
    with zipfile.ZipFile(path) as zf:
        names = [n for n in zf.namelist() if re.search(r"RawData\d*\.xml$", n)]
        if not names:
            raise ValueError(f"No RawData*.xml in {path}")
        if len(names) > 1:  # multi-range scans: merging ranges is a choice the user must make
            raise ValueError(f"{path} holds {len(names)} scan ranges ({', '.join(sorted(names))}); "
                             "export each range as its own file")
        root = ET.fromstring(zf.read(names[0]))
    axes = [a.get("AxisId") for a in root.iter() if _local(a.tag) == "ScanAxisInfo"]
    if "TwoTheta" not in axes:
        raise ValueError(f"No TwoTheta scan axis in {path}: {axes}")
    col = 2 + axes.index("TwoTheta")  # <Datum>: time, flag, one value per axis, counts
    rows = [d.text.split(",") for d in root.iter() if _local(d.tag) == "Datum" and d.text]
    tt = np.array([float(r[col]) for r in rows])
    counts = np.array([float(r[-1]) for r in rows])
    found = {}
    for el in root.iter():
        tag = _local(el.tag)
        if tag in ("WaveLengthAlpha1", "WaveLengthAlpha2", "WaveLengthRatio") and el.get("Value") and tag not in found:
            found[tag] = float(el.get("Value"))
    wl = {"ka1": found.get("WaveLengthAlpha1"), "ka2": found.get("WaveLengthAlpha2"), "ratio": found.get("WaveLengthRatio")}
    return pd.DataFrame({"two_theta": tt, "intensity": counts}), wl


def load_xrdml(path: Path) -> tuple[pd.DataFrame, dict]:
    """2theta and counts from the single <dataPoints> block, with xmlns and xsi:* attributes stripped."""
    text = path.read_bytes().decode("utf-8", errors="replace")
    text = re.sub(r'\sxmlns(:\w+)?="[^"]+"', "", text)
    text = re.sub(r'\sxsi:\w+="[^"]*"', "", text)
    root = ET.fromstring(text)
    tt_all, y_all = [], []
    for dp in root.iter("dataPoints"):
        pos = next((p for p in dp.findall("positions") if (p.get("axis") or "").lower() == "2theta"), None)
        ints = dp.find("intensities")
        if ints is None:
            ints = dp.find("counts")
        if pos is None or ints is None or not ints.text:
            continue
        y = np.array(ints.text.split(), dtype=float)
        start, end = pos.find("startPosition"), pos.find("endPosition")
        if start is not None and end is not None:
            tt = np.linspace(float(start.text), float(end.text), y.size)
        else:
            lst = pos.find("listPositions")
            if lst is None:
                continue
            tt = np.array(lst.text.split(), dtype=float)
        tt_all.append(tt)
        y_all.append(y)
    if not tt_all:
        raise ValueError(f"No 2theta data in {path}")
    if len(tt_all) > 1:  # several scans in one file would interleave after sorting
        raise ValueError(f"{path} holds {len(tt_all)} scans (<dataPoints> blocks); export each scan as its own file")

    def num(tag):
        el = root.find(f".//usedWavelength/{tag}")
        return float(el.text) if el is not None and el.text else None

    wl = {"ka1": num("kAlpha1"), "ka2": num("kAlpha2"), "ratio": num("ratioKAlpha2KAlpha1")}
    return pd.DataFrame({"two_theta": tt_all[0], "intensity": y_all[0]}), wl


def load_xrd(path: Path) -> tuple[pd.DataFrame, dict]:
    """Any supported XRD scan as (two_theta, intensity) plus Kα1, Kα2 (Å) and Kα2/Kα1 ratio if stored."""
    suffix = path.suffix.lower()
    if suffix == ".brml":
        return load_brml(path)
    if suffix == ".xrdml":
        return load_xrdml(path)
    df = load_data(path).select_dtypes("number").dropna(axis=1, how="all")
    if df.shape[1] < 2:
        raise ValueError(f"{path}: need two numeric columns, got {list(df.columns)}")
    return pd.DataFrame({"two_theta": df.iloc[:, 0].to_numpy(), "intensity": df.iloc[:, 1].to_numpy()}), {}


CU_KA1, CU_KA2 = 1.54056, 1.54439  # Å, used when neither the file nor the input gives a wavelength
MIN_R2 = 0.8  # fits below this are reported but not used for sizes
RESOLVED = 1.2  # a peak narrower than 1.2 × the instrument FWHM is resolution-limited
PEAK_COLUMNS = ["scan", "two_theta_deg", "d_spacing_A", "height", "fwhm_deg", "fwhm_corrected_deg",
                "eta", "fit_r2", "size_nm", "flag"]


def doublet(x, amplitude, center, fwhm, fraction, c, ratio, lam_ratio):
    """Kα1 pseudo-Voigt at `center` plus Kα2 (same FWHM and shape, `ratio` × the area) at the 2θ of λ2/λ1."""
    s2 = np.clip(lam_ratio * np.sin(np.radians(center / 2)), -1, 1)
    center2 = 2 * np.degrees(np.arcsin(s2))
    return (pvoigt(x, amplitude, center, fwhm / 2, fraction)
            + pvoigt(x, ratio * amplitude, center2, fwhm / 2, fraction) + c)


DOUBLET = Model(doublet)


def ka2_shift(center, lam_ratio):
    """2θ(Kα2) − 2θ(Kα1) in degrees at a Kα1 position."""
    return 2 * np.degrees(np.arcsin(min(1.0, lam_ratio * np.sin(np.radians(center / 2))))) - center


def fit_peak(x, y, center, half_window, ratio=0.0, lam_ratio=1.0):
    """Kα1/Kα2 pseudo-Voigt doublet + constant (single peak when ratio is 0); None if unusable.

    The window reaches past the Kα2 line on the high-angle side."""
    lo, hi = center - half_window, center + half_window + (ka2_shift(center, lam_ratio) if ratio > 0 else 0.0)
    m = (x >= lo) & (x <= hi)
    if np.count_nonzero(m) < 8:
        return None
    xs, ys = x[m], y[m]
    fw0 = max(4 * float(np.median(np.diff(xs))), 0.05)
    pars = DOUBLET.make_params(amplitude=max(float(ys.max() - ys.min()), 1e-9) * fw0, center=center, fwhm=fw0,
                               fraction=0.5, c=float(ys.min()), ratio=ratio, lam_ratio=lam_ratio)
    pars["ratio"].vary = pars["lam_ratio"].vary = False
    pars["fraction"].set(min=0, max=1)
    pars["fwhm"].set(min=1e-4, max=2 * half_window)
    pars["amplitude"].set(min=0)
    pars["center"].set(min=center - half_window / 2, max=center + half_window / 2)
    try:
        res = DOUBLET.fit(ys, pars, x=xs)
    except Exception:  # lmfit can fail on flat or clipped windows
        return None
    p = res.params
    fwhm, c = p["fwhm"].value, p["center"].value
    if not np.isfinite(fwhm) or fwhm <= 0 or fwhm >= 2 * half_window or abs(c - center) >= half_window / 2:
        return None
    ss_tot = float(np.sum((ys - ys.mean()) ** 2))
    r2 = 1 - float(np.sum(res.residual ** 2)) / ss_tot if ss_tot > 0 else 0.0
    height = float(pvoigt(np.array([c]), p["amplitude"].value, c, fwhm / 2, p["fraction"].value)[0])
    return {"center": c, "fwhm": fwhm, "eta": p["fraction"].value, "height": height, "r2": r2}


def drop_ka2_partners(peaks, step, lam_ratio):
    """Drop detected peaks that sit on the Kα2 line of a stronger peak; the doublet fit models them."""
    keep = []
    for pk in sorted(peaks, key=lambda p: p.prominence or 0, reverse=True):
        if any(abs(pk.position - (k.position + ka2_shift(k.position, lam_ratio))) <= max(2 * step, 0.03)
               for k in keep):
            continue
        keep.append(pk)
    return keep


def analyse(scan: Path, out: Path, wavelength: str, inst: float, k: float, min_pct: float, max_peaks: int, style: str):
    df, wl_file = load_xrd(scan)
    df = df.sort_values("two_theta").drop_duplicates("two_theta")
    x, y = df["two_theta"].to_numpy(), df["intensity"].to_numpy()
    use_file = wavelength in ("auto", "0", "0.0") or float(wavelength) <= 0
    if use_file and wl_file.get("ka1"):
        wl, wl_source = wl_file["ka1"], "file"
        ka2, ratio = wl_file.get("ka2"), wl_file.get("ratio")
        if ka2 and ratio is None:
            ratio = 0.5
    elif use_file:
        wl, wl_source, ka2, ratio = CU_KA1, "Cu Ka1 default", CU_KA2, 0.5
    else:
        wl, wl_source = float(wavelength), "input"
        # a Cu Kα1 input keeps the Cu Kα2 line; any other input wavelength is fitted as one line
        ka2, ratio = (CU_KA2, 0.5) if abs(wl - CU_KA1) < 1e-3 else (None, None)
    ratio = float(ratio) if ka2 and ratio else 0.0
    lam_ratio = ka2 / wl if ratio > 0 else 1.0
    step = float(np.median(np.diff(x)))
    # SNIP background (window grows to ~2° of 2θ), then a light Savitzky-Golay smooth for peak picking only
    y, background, _ = correct_baseline(x, y, method="snip", n_iter=max(10, min(400, int(2.0 / step))))
    y_s = smooth(y, method="savgol", window=max(5, int(0.08 / step) | 1), order=2) if x.size > 50 else y
    found = find_peaks_auto(x, y_s, height=0.0, prominence=min_pct / 100 * float(y_s.max()),
                            distance=max(3, int(0.15 / step)), calc_fwhm=False, calc_area=False)
    candidates = drop_ka2_partners(found.peaks, step, lam_ratio) if ratio > 0 else list(found.peaks)
    strongest = sorted(candidates, key=lambda p: p.prominence or 0, reverse=True)[:max_peaks]
    rows, valid = [], []
    all_pos = np.array([p.position for p in strongest])
    for pk in sorted(strongest, key=lambda p: p.position):
        # Window from the smoothed peak's width at half prominence (the method praxis adopted after 1.0.0),
        # kept short of the nearest other detected peak so one doublet fits one reflection
        w_pts = float(peak_widths(y_s, [pk.index], rel_height=0.5)[0][0])
        others = np.abs(all_pos[all_pos != pk.position] - pk.position)
        half = float(np.clip(2.5 * w_pts * step, 0.25, 3.0))
        if others.size:
            half = max(min(half, 0.6 * float(others.min())), 4 * step)
        fit = fit_peak(x, y, pk.position, half_window=half, ratio=ratio, lam_ratio=lam_ratio)
        row = {"scan": scan.name, "two_theta_deg": round(pk.position, 4), "height": round(pk.height, 1),
               "fwhm_deg": "", "fwhm_corrected_deg": "", "eta": "", "fit_r2": "", "size_nm": "", "flag": ""}
        if fit is None:
            row["flag"] = "fit failed"
            row["d_spacing_A"] = round(calc_d_spacing(pk.position, wl), 4)
            rows.append(row)
            continue
        tt = fit["center"]
        row.update(two_theta_deg=round(tt, 4), d_spacing_A=round(calc_d_spacing(tt, wl), 4), height=round(fit["height"], 1),
                   fwhm_deg=round(fit["fwhm"], 4), eta=round(fit["eta"], 3), fit_r2=round(fit["r2"], 4))
        beta = fit["fwhm"]
        if fit["r2"] < MIN_R2 or fit["fwhm"] < 3 * step:
            row["flag"] = "poor fit" if fit["r2"] < MIN_R2 else "undersampled"
            rows.append(row)
            continue
        if inst > 0:
            if beta < RESOLVED * inst:
                row["flag"] = "resolution-limited"
                rows.append(row)
                continue
            beta = float(np.sqrt(beta**2 - inst**2))  # quadrature: Gaussian-profile assumption, as praxis
        row["fwhm_corrected_deg"] = round(beta, 4)
        size = scherrer_size(beta, tt, wl, K=k)
        row["size_nm"] = round(size, 1)
        flags = [] if inst > 0 else ["no instrument correction: lower bound"]
        if ratio <= 0:
            flags.append("Ka2 not modelled")
        row["flag"] = "; ".join(flags)
        rows.append(row)
        valid.append(XRDPeak(two_theta=tt, d_spacing=0.0, intensity=pk.height, fwhm=beta, fwhm_rad=np.radians(beta)))

    sizes = [r["size_nm"] for r in rows if r["size_nm"] != ""]
    size_flag = "" if inst > 0 else "no instrument correction: sizes are lower bounds, often instrument-limited"
    if ratio <= 0:
        size_flag = "; ".join(f for f in (size_flag, "Ka2 not modelled") if f)
    summary = {"scan": scan.name, "wavelength_A": wl, "wavelength_source": wl_source,
               "ka2_A": ka2 if ratio > 0 else None, "ka2_ratio": ratio if ratio > 0 else None,
               "points": int(x.size), "two_theta_min": round(float(x.min()), 3), "two_theta_max": round(float(x.max()), 3),
               "step_deg": round(step, 5), "peaks_found": found.n_peaks, "peaks_fitted": sum(1 for r in rows if r["fwhm_deg"] != ""),
               "instrument_fwhm_deg": inst, "scherrer_k": k,
               "median_size_nm": round(float(np.median(sizes)), 1) if sizes else None, "size_flag": size_flag,
               "wh_size_nm": None, "wh_strain": None, "wh_r2": None, "wh_peaks": len(valid), "wh_flag": ""}
    summary["wh_flag"] = wh_gate(valid, wl, k, inst, ratio, summary)

    out.mkdir(parents=True, exist_ok=True)
    with open(out / "peaks.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=PEAK_COLUMNS)
        w.writeheader()
        w.writerows(rows)
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    # measured intensity and the SNIP background under it, per point
    df.assign(background=background).to_csv(out / "curve.csv", index=False)

    apply_style(style)
    fig, ax = plt.subplots()
    ax.plot(x, y + background, lw=0.6, color="black")
    ax.plot(x, background, lw=0.4, color="0.6")
    for r in rows:
        if r["size_nm"] != "":
            ax.annotate(f"{r['size_nm']:.0f} nm",
                        (r["two_theta_deg"], r["height"] + float(np.interp(r["two_theta_deg"], x, background))), xytext=(0, 4), textcoords="offset points",
                        ha="center", fontsize=5, rotation=90)
    ax.set_ylim(top=float((y + background).max()) * 1.18)  # room for the size labels
    ax.set_xlabel("2θ (°)")
    ax.set_ylabel("Intensity (counts)")
    ax.set_title(scan.stem, fontsize=6)
    fig.savefig(out / "pattern.png", bbox_inches="tight")
    fig.savefig(out / "pattern.svg", bbox_inches="tight")
    plt.close(fig)
    print(json.dumps(summary))


def wh_gate(valid, wl, k, inst, ratio, summary) -> str:
    """Williamson-Hall size and strain go into `summary` only when they can be trusted; else the reason."""
    if inst <= 0:
        return "no instrument correction"
    if ratio <= 0:
        return "Ka2 not modelled"
    if len(valid) < 3:
        return "fewer than 3 usable peaks"
    wh = williamson_hall(valid, wl, K=k)
    slope, intercept = np.polyfit(wh["x"], wh["y"], 1)
    if slope <= 0 or intercept <= 0:
        return "negative slope or intercept: model does not fit"
    # largest size the instrument resolves: sample FWHM at the 1.2 × instrument limit, at the median peak angle
    theta = np.radians(np.median([p.two_theta for p in valid]) / 2)
    beta_min = np.radians(inst * np.sqrt(RESOLVED**2 - 1))
    d_max_nm = k * wl / (beta_min * np.cos(theta)) / 10
    if wh["size_nm"] > d_max_nm:
        return f"size above the instrument-limited range ({d_max_nm:.0f} nm)"
    summary.update(wh_size_nm=round(wh["size_nm"], 1), wh_strain=float(f"{wh['strain']:.3e}"), wh_r2=round(wh["r_squared"], 3))
    return ""


def summary(results: Path, out_csv: Path, out_fig: Path, style: str):
    dirs = sorted((p.parent for p in results.glob("*/summary.json")), key=lambda d: d.name)
    summaries = [json.loads((d / "summary.json").read_text()) for d in dirs]
    if not summaries:
        sys.exit(f"No summary.json under {results}")
    cols = list(summaries[0])
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(summaries)
    apply_style(style)
    n = len(summaries)
    fig, ax = plt.subplots(figsize=(3.5, 1.0 + 0.35 * n))
    offset = 0.0
    for d, s in zip(dirs, summaries):
        df = pd.read_csv(d / "curve.csv")
        x, y = df["two_theta"].to_numpy(), df["intensity"].to_numpy()
        y = (y - y.min()) / (y.max() - y.min())
        ax.plot(x, y + offset, lw=0.5)
        ax.text(1.01, offset + 0.1, s["scan"], fontsize=4, ha="left", transform=ax.get_yaxis_transform())
        offset += 1.1
    ax.set_xlabel("2θ (°)")
    ax.set_ylabel("Normalised intensity (offset)")
    ax.set_yticks([])
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig, bbox_inches="tight")
    plt.close(fig)


def selftest():
    # Synthetic Cu Kα1/Kα2 doublet (ratio 0.5) of known FWHM on a flat background, at low and high angle.
    lam = CU_KA2 / CU_KA1
    x = np.arange(20, 100, 0.01)
    y = 50 + sum(doublet(x, 300.0, c, 0.25, 0.3, 0.0, 0.5, lam) for c in (30.0, 85.0))
    for c in (30.0, 85.0):
        fit = fit_peak(x, y, c, 0.6, ratio=0.5, lam_ratio=lam)
        assert fit and abs(fit["fwhm"] - 0.25) < 0.005 and abs(fit["center"] - c) < 0.005, fit
    single = fit_peak(x, y, 85.0, 0.6)  # the same peak fitted as one line comes out broader
    assert single is None or single["fwhm"] > 0.27, single
    size = scherrer_size(0.25, 30.0, CU_KA1, K=0.9)
    assert 32 < size < 34, size  # 0.9 * 1.54056 Å / (0.004363 rad * cos 15°) = 32.9 nm
    s = {}
    assert wh_gate([], CU_KA1, 0.9, 0.0, 0.5, s) == "no instrument correction" and not s
    print("selftest ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", nargs="?", choices=["analyse", "summary"])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--scan", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--wavelength", default="auto")
    ap.add_argument("--instrument-fwhm", type=float, default=0.0)
    ap.add_argument("--k", type=float, default=0.9)
    ap.add_argument("--min-height-pct", type=float, default=5.0)
    ap.add_argument("--max-peaks", type=lambda v: int(float(v)), default=12)
    ap.add_argument("--style", default="nature")
    ap.add_argument("--results", type=Path)
    ap.add_argument("--out-csv", type=Path)
    ap.add_argument("--out-figure", type=Path)
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.cmd == "analyse":
        analyse(a.scan, a.out, a.wavelength, a.instrument_fwhm, a.k, a.min_height_pct, a.max_peaks, a.style)
    elif a.cmd == "summary":
        summary(a.results, a.out_csv, a.out_figure, a.style)
    else:
        ap.error("give a command or --selftest")

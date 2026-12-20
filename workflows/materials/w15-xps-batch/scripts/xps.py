"""XPS batch steps: analyse every region of one VAMAS file, then summarise every file.

Each block of a VAMAS (.vms) file is read with the `vamas` package. Intensities
become counts per second (counts / (dwell time x scans)) unless the variable's unit is
already `c/s`; a kinetic-energy axis
becomes binding energy (source energy - KE). The energy scale is shifted by the
calibration chosen: `file` uses the CasaXPS line `Calib M = <measured> A =
<actual> BE ADD` stored in the block comment (the stored axis is never
calibrated), `c1s` puts the C 1s maximum at the given value, `none` keeps the
measured scale. Per region: a Shirley (iterated) or straight end-point
background over the CasaXPS region limits when the file has them, else over the
whole block, the background-subtracted area, the position and FWHM of the
largest peak and a figure. Atomic % only from relative sensitivity factors
(RSFs) the file's CasaXPS regions carry or the user gives; no RSF library ships
with this flow. When the block carries a Transmission variable, the areas used for
atomic % are transmission-corrected (net counts divided by the transmission channel
by channel, as CasaXPS does for the RSFs it stores); otherwise the summary says so.
Hidden files and files that cannot be read become skipped rows.

Usage:
    xps.py analyse --file FILE --out DIR [--background shirley|linear] [--calibration file|c1s|none]
                   [--c1s-be 284.8] [--rsf 'C1s=0.278;O1s=0.78'] [--style nature]
    xps.py summary --results DIR --out-csv FILE --out-figure FILE [--runs DIR] [--style nature]
    xps.py --selftest
"""

import argparse
import csv
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from praxis.core.utils import apply_style
from vamas import Vamas

ENDPOINT_POINTS = 3  # background end points are the mean of this many channels at each region end
LARGE_SHIFT_EV = 2.0  # calibration shifts above this point to sample charging
SURVEY_MARGIN_EV = 2.0  # extra width on each side of a region window when it is applied to the survey
CALIB_RE = re.compile(r"Calib M = ([-\d.eE+]+) A = ([-\d.eE+]+) BE ADD")
REGION_RE = re.compile(r"CASA region \(\*(.*?)\*\) \(\*(.*?)\*\) ([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)")
COMP_RE = re.compile(r"CASA comp \(\*(.*?)\*\) \(\*(.*?)\*\) Area ([-\d.eE+]+) .*? Position ([-\d.eE+]+)")


def shirley(be: np.ndarray, y: np.ndarray, n_end: int = ENDPOINT_POINTS, tol: float = 1e-7, max_iter: int = 200):
    """Iterated Shirley background on an ascending binding-energy axis (rises toward high BE)."""
    lo, hi = y[:n_end].mean(), y[-n_end:].mean()
    bg = np.full(y.size, lo)
    for _ in range(max_iter):
        s = y - bg
        cum = np.concatenate([[0.0], np.cumsum((s[1:] + s[:-1]) / 2 * np.diff(be))])
        if cum[-1] <= 0:
            return None
        new = lo + (hi - lo) * cum / cum[-1]
        if np.max(np.abs(new - bg)) < tol * max(abs(hi - lo), 1e-12):
            return new
        bg = new
    return None


def linear(be: np.ndarray, y: np.ndarray, n_end: int = ENDPOINT_POINTS):
    lo, hi = y[:n_end].mean(), y[-n_end:].mean()
    return lo + (hi - lo) * (be - be[0]) / (be[-1] - be[0])


def main_peak(be: np.ndarray, net: np.ndarray):
    """Position (3-point parabola) and FWHM (interpolated half-maximum crossings) of the largest peak."""
    i = int(np.argmax(net))
    pos = float(be[i])
    if 0 < i < be.size - 1:
        y0, y1, y2 = net[i - 1 : i + 2]
        den = y0 - 2 * y1 + y2
        if den < 0:
            pos += 0.5 * (y0 - y2) / den * (be[i + 1] - be[i])
    half = net[i] / 2
    left = np.where(net[:i] < half)[0]
    right = np.where(net[i:] < half)[0]
    if not left.size or not right.size:
        return pos, None
    a, b = left[-1], i + right[0]
    xl = np.interp(half, [net[a], net[a + 1]], [be[a], be[a + 1]])
    xr = np.interp(half, [net[b], net[b - 1]], [be[b], be[b - 1]])
    return pos, float(xr - xl)


def _key(name: str) -> str:
    return re.sub(r"\s+", "", name).lower()


def parse_rsf(text: str) -> dict[str, float]:
    """'C1s=0.278;O1s=0.78' (spaces optional) -> {'c1s': 0.278, 'o1s': 0.78}; 'none' or empty -> {}."""
    out = {}
    if (text or "").strip().lower() in ("", "none"):
        return out
    for part in filter(None, (p.strip() for p in re.split(r"[;,]", text))):
        key, _, val = part.partition("=")
        if not val:
            raise ValueError(f"RSF entry '{part}' must look like 'C1s=0.278'")
        out[_key(key)] = float(val)
    return out


def read_blocks(path: Path):
    v = Vamas(str(path))
    blocks = []
    for b in v.blocks:
        cv = b.corresponding_variables
        y = np.asarray(cv[0].y_values, float)
        x = b.x_start + b.x_step * np.arange(y.size)
        label = (b.x_label or "").lower()
        hv = float(b.analysis_source_characteristic_energy or 0)
        if "kinetic" in label:
            if hv <= 0:
                raise ValueError(f"{path.name} {b.block_identifier}: kinetic-energy axis without a source energy")
            be = hv - x
        elif "binding" in label:
            be = x.astype(float)
        else:
            raise ValueError(f"{path.name} {b.block_identifier}: x axis '{b.x_label}' is not kinetic or binding energy")
        dwell = float(b.signal_collection_time or 0)
        scans = int(b.num_scans_to_compile_block or 1) or 1
        y_unit = (cv[0].unit or "").strip().lower()
        per_s = y_unit == "c/s"  # already a rate: no dwell x scans division
        cps = y / (dwell * scans) if dwell > 0 and not per_s else y
        trans = np.asarray(cv[1].y_values, float) if len(cv) > 1 and "trans" in (cv[1].label or "").lower() else None
        comment = b.block_comment or ""
        calib = CALIB_RE.search(comment)
        region = REGION_RE.search(comment)
        species = (b.species_label or "").strip()
        transition = (b.transition_or_charge_state_label or "").strip()
        wide = species.lower() in ("wide", "survey") or (transition.lower() in ("none", "") and b.x_step >= 0.5)
        blocks.append({
            "id": b.block_identifier.strip(), "species": species, "transition": transition, "wide": bool(wide),
            "be_raw": be, "cps": cps, "transmission": trans, "kinetic": "kinetic" in label, "hv": hv,
            "pass_energy": b.analyzer_pass_energy_or_retard_ratio_or_mass_res, "dwell_s": dwell, "scans": scans,
            "units": "counts/s" if dwell > 0 or per_s else f"as stored ({y_unit or 'no unit'})",
            "calib": (float(calib.group(1)), float(calib.group(2))) if calib else None,
            "region": region, "components": COMP_RE.findall(comment),
            "smoothing_note": "Sm " in comment,
        })
    return v, blocks


def region_window(blk):
    """Calibrated BE limits of the CasaXPS region (stored in the calibrated frame, as kinetic energy when the axis is KE)."""
    r = blk["region"]
    if not r:
        return None
    a, b = float(r.group(3)), float(r.group(4))
    if blk["kinetic"]:
        a, b = blk["hv"] - a, blk["hv"] - b
    # the region and component positions in the comment are already calibrated
    return min(a, b), max(a, b)


def analyse(path: Path, out: Path, background: str, calibration: str, c1s_be: float, rsf_text: str, style: str):
    out.mkdir(parents=True, exist_ok=True)
    _, blocks = read_blocks(path)
    user_rsf = parse_rsf(rsf_text)
    flags = []

    calibs = {b["calib"] for b in blocks if b["calib"]}
    shift, cal_note = 0.0, "none: measured energy scale"
    if calibration == "file":
        if len(calibs) > 1:
            flags.append("blocks carry different CasaXPS calibrations; each block uses its own")
        if calibs:
            m, a = sorted(calibs)[0]
            shift = a - m
            cal_note = f"file: CasaXPS calibration in the block comment, measured {m:.3f} eV set to {a:.3f} eV (shift {shift:+.3f} eV)"
        else:
            cal_note = "file: no CasaXPS calibration in the file, measured energy scale kept"
    elif calibration == "c1s":
        c1s = [b for b in blocks if b["species"].upper() == "C" and b["transition"].lower() == "1s"]
        if not c1s:
            raise ValueError(f"{path.name}: calibration 'c1s' needs a C 1s block")
        b = c1s[0]
        o = np.argsort(b["be_raw"])
        be, y = b["be_raw"][o], b["cps"][o]
        bg = shirley(be, y)
        pos, _ = main_peak(be, y - (bg if bg is not None else linear(be, y)))
        shift = c1s_be - pos
        cal_note = f"c1s: C 1s maximum at {pos:.3f} eV moved to {c1s_be:.3f} eV (shift {shift:+.3f} eV)"
    if abs(shift) > LARGE_SHIFT_EV:
        flags.append(f"calibration shift {shift:+.2f} eV: the sample charged; check the neutraliser and the reference")
    cal_caveat = ("Adventitious C 1s referencing is arbitrary and spreads reported binding energies; "
                  "do not read chemical shifts of a few tenths of an eV between samples from it.")

    rows, curves = [], {}
    for blk in blocks:
        bshift = shift
        if calibration == "file" and blk["calib"]:
            bshift = blk["calib"][1] - blk["calib"][0]
        be_all = blk["be_raw"] + bshift
        o = np.argsort(be_all)
        be_all, y_all = be_all[o], blk["cps"][o]
        t_all = blk["transmission"][o] if blk["transmission"] is not None else None
        name = f"{blk['species']} {blk['transition']}".strip() if not blk["wide"] else "survey"
        row = {"block": blk["id"], "region": name, "pass_energy_eV": blk["pass_energy"], "scans": blk["scans"],
               "dwell_s": blk["dwell_s"], "points": int(be_all.size), "units": blk["units"],
               "shift_eV": round(bshift, 4), "background": background, "window": "", "be_low": None, "be_high": None,
               "area": None, "area_tc": None, "transmission_mean": None, "peak_be": None, "fwhm_eV": None, "rsf": None, "rsf_source": "",
               "file_components": "", "flags": []}
        if blk["wide"]:
            row["window"] = "survey: no background"
            rows.append(row)
            curves[blk["id"]] = (name, be_all, y_all, None, None)
            continue
        win = region_window(blk)
        if win:
            # CasaXPS stores region limits in its own calibrated frame; move them to the frame used here
            file_shift = blk["calib"][1] - blk["calib"][0] if blk["calib"] else 0.0
            lo, hi = win[0] - file_shift + bshift, win[1] - file_shift + bshift
            row["window"] = "CasaXPS region in the file"
        else:
            lo, hi = be_all[0], be_all[-1]
            row["window"] = "whole block"
        sel = (be_all >= lo - 1e-6) & (be_all <= hi + 1e-6)
        if sel.sum() < 2 * ENDPOINT_POINTS + 3:
            row["flags"].append("region window has too few points")
            rows.append(row)
            continue
        be, y = be_all[sel], y_all[sel]
        bg = shirley(be, y) if background == "shirley" else linear(be, y)
        if bg is None:
            row["flags"].append("Shirley background did not converge: the window does not reach the background on both sides")
            bg = linear(be, y)
            row["background"] = "linear (Shirley failed)"
        net = y - bg
        area = float(np.trapezoid(net, be))
        pos, fwhm = main_peak(be, net)
        row.update(be_low=round(float(be[0]), 3), be_high=round(float(be[-1]), 3), area=round(area, 3),
                   peak_be=round(pos, 3), fwhm_eV=round(fwhm, 3) if fwhm else None)
        if t_all is not None:
            row["transmission_mean"] = round(float(t_all[sel].mean()), 5)
            if (t_all[sel] > 0).all():
                row["area_tc"] = round(float(np.trapezoid(net / t_all[sel], be)), 3)
        step = float(np.median(np.diff(be)))
        noise = float(np.std(np.diff(y)) / np.sqrt(2))
        i_max = int(np.argmax(net))
        if area <= 0 or net[i_max] < 3 * noise:
            row["flags"].append("no clear peak: maximum below 3x the channel noise")
        elif i_max < 3 or i_max > be.size - 4:
            row["flags"].append("maximum at the window edge: the peak is outside or cut by the window")
        elif fwhm is not None and fwhm < 3 * step:
            row["flags"].append("FWHM below 3 channels: a spike, not a peak")
        if net.min() < -0.1 * net.max():
            row["flags"].append("background crosses the data: widen the window or use the other background")
        key = _key(name)
        if key in user_rsf:
            row["rsf"], row["rsf_source"] = user_rsf[key], "user input"
        elif blk["region"]:
            row["rsf"], row["rsf_source"] = float(blk["region"].group(5)), "CasaXPS region in the file"
        if blk["components"]:
            row["file_components"] = "; ".join(f"{n} {float(a):.1f} at {blk['hv'] - float(p) if blk['kinetic'] else float(p):.2f} eV (file frame)"
                                               for n, _, a, p in blk["components"])
            casa = sum(float(a) for _, _, a, _ in blk["components"])
            if casa > 0 and abs(area / casa - 1) > 0.15:
                row["flags"].append(f"area differs from the file's CasaXPS component sum ({casa:.1f}) by more than 15 %")
        if blk["smoothing_note"]:
            row["flags"].append("CasaXPS processing history lists smoothing; the stored data are unsmoothed")
        rows.append(row)
        curves[blk["id"]] = (name, be_all, y_all, (be, bg), row)
    tc = all(r["area_tc"] is not None for r in rows if r["rsf"] and r["area"] and r["area"] > 0)
    survey_t = {b["id"]: b["transmission"][np.argsort(b["be_raw"])] for b in blocks if b["wide"] and b["transmission"] is not None}

    # Atomic % from the regions with an RSF, one region per element (the first one).
    quant, seen = [], set()
    for r in rows:
        if r["rsf"] and r["area"] and r["area"] > 0:
            element = r["region"].split()[0]
            if element in seen:
                r["flags"].append(f"second region of {element}: not in atomic %")
                continue
            seen.add(element)
            quant.append(r)
    missing = [r["region"] for r in rows if r["region"] != "survey" and r["area"] and not r["rsf"]]
    atomic = []
    akey = "area_tc" if tc else "area"
    if quant:
        tot = sum(r[akey] / r["rsf"] for r in quant)
        for r in quant:
            atomic.append({"region": r["region"], akey: r[akey], "rsf": r["rsf"], "rsf_source": r["rsf_source"],
                           "atomic_pct": round(100 * r[akey] / r["rsf"] / tot, 2)})
        # Same windows on the survey, when there is one.
        surveys = [(k, c) for k, c in curves.items() if c[0] == "survey"]
        if surveys and tc and not (surveys[0][0] in survey_t and (survey_t[surveys[0][0]] > 0).all()):
            surveys = []  # no transmission on the survey: no like-for-like cross-check
        if surveys:
            sid, (_, sbe, sy, _, _) = surveys[0]
            if tc:
                sy = sy / survey_t[sid]
            sv = {}
            for r in quant:
                # survey peaks are broader (higher pass energy): widen each window and use one end channel per side
                sel = (sbe >= r["be_low"] - SURVEY_MARGIN_EV) & (sbe <= r["be_high"] + SURVEY_MARGIN_EV)
                bg = None
                if sel.sum() >= 5:
                    bg = shirley(sbe[sel], sy[sel], n_end=1) if background == "shirley" else linear(sbe[sel], sy[sel], n_end=1)
                a = float(np.trapezoid(sy[sel] - bg, sbe[sel])) if bg is not None else 0.0  # sy is transmission-corrected when tc
                if a <= 0:
                    flags.append(f"no survey atomic %: the {r['region']} window does not reach the background on the survey")
                    sv = {}
                    break
                sv[r["region"]] = a / r["rsf"]
            stot = sum(sv.values())
            for row in atomic:
                row["survey_atomic_pct"] = round(100 * sv[row["region"]] / stot, 2) if sv else None
    quant_note = (("atomic % = (transmission-corrected area / RSF) normalised over the regions listed: net counts divided "
                   "by the file's Transmission variable channel by channel, the convention of RSFs stored by CasaXPS; no "
                   "escape-depth correction") if tc else
                  ("atomic % = (area / RSF) normalised over the regions listed; the file has no Transmission variable, so "
                   "the areas are not transmission-corrected: use RSFs defined for uncorrected areas")) if atomic else (
                  "areas only: the file has no RSFs and none were given; atomic % needs the RSF set of the instrument")
    if atomic and any(a.get("survey_atomic_pct") is not None for a in atomic):
        flags.append("survey atomic % uses the high-resolution windows widened by 2 eV on the coarser survey: a cross-check only")
    if atomic and missing:
        flags.append("regions without an RSF are not in atomic %: " + ", ".join(missing))

    with (out / "regions.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({**r, "flags": "; ".join(r["flags"])})
    if atomic:
        with (out / "atomic_percent.csv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(atomic[0].keys()))
            w.writeheader()
            w.writerows(atomic)

    apply_style(style)
    for bid, (name, be_all, y_all, fit, row) in curves.items():
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", bid).strip("_")
        with (out / f"{safe}.csv").open("w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["binding_energy_eV", "intensity_cps", "background_cps"])
            bgi = np.interp(be_all, fit[0], fit[1], left=np.nan, right=np.nan) if fit else np.full(be_all.size, np.nan)
            w.writerows(zip(np.round(be_all, 4), np.round(y_all, 4), np.round(bgi, 4)))
        fig, ax = plt.subplots()
        ax.plot(be_all, y_all, lw=0.8, color="black", label="data")
        if fit:
            ax.plot(fit[0], fit[1], lw=0.8, color="C1", label=row["background"])
            ax.fill_between(fit[0], fit[1], np.interp(fit[0], be_all, y_all), color="C0", alpha=0.25, lw=0)
            if row["peak_be"]:
                ax.axvline(row["peak_be"], lw=0.5, ls=":", color="grey")
        ax.set_xlim(be_all.max(), be_all.min())
        ax.set_xlabel("Binding energy (eV)")
        ax.set_ylabel(f"Intensity ({'counts/s' if row is None or row['units'] == 'counts/s' else 'a.u.'})")
        ax.set_title(f"{path.stem} · {name}", fontsize="small")
        ax.legend(frameon=False, fontsize="x-small")
        fig.tight_layout()
        fig.savefig(out / f"{safe}.png", dpi=300)
        plt.close(fig)

    summary = {"file": path.name, "blocks": len(blocks), "calibration": cal_note, "calibration_caveat": cal_caveat,
               "background": background, "intensity_units": blocks[0]["units"], "source_energy_eV": blocks[0]["hv"],
               "quantification": quant_note, "atomic_percent": atomic, "flags": flags}
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps({k: summary[k] for k in ("file", "calibration", "quantification", "flags")}))


def analyse_or_skip(path: Path, out: Path, *args):
    """Analyse one file; a file that cannot be read becomes a skipped row instead of failing the run."""
    if path.name.startswith(".") or not path.is_file():
        reason = "hidden file" if path.name.startswith(".") else "not a file"
    elif path.suffix.lower() != ".vms":
        reason = "not a VAMAS .vms file"
    else:
        try:
            return analyse(path, out, *args)
        except Exception as e:  # noqa: BLE001 - any unreadable file is reported, not fatal
            reason = f"{type(e).__name__}: {e}"
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").write_text(json.dumps({"file": path.name, "skipped": reason}, indent=1))
    print(f"skipped {path.name}: {reason}")


FIELDS = ["file", "region", "block", "peak_be", "fwhm_eV", "area", "area_tc", "rsf", "atomic_pct", "shift_eV", "background", "window",
          "region_flags", "file_flags", "calibration"]


def summary(results: Path, out_csv: Path, out_fig: Path, style: str, runs: Path | None = None):
    files = sorted(results.glob("*/summary.json")) if results.is_dir() else []
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    rows, seen, done = [], set(), []
    for f in files:
        s = json.loads(f.read_text())
        seen.add(s["file"])
        if s.get("skipped"):
            rows.append({k: "" for k in FIELDS} | {"file": s["file"], "file_flags": f"skipped: {s['skipped']}"})
            continue
        done.append(f)
        regions = list(csv.DictReader((f.parent / "regions.csv").open()))
        at = {a["region"]: a["atomic_pct"] for a in s["atomic_percent"]}
        for r in regions:
            rows.append({"file": s["file"], "region": r["region"], "block": r["block"], "peak_be": r["peak_be"],
                         "fwhm_eV": r["fwhm_eV"], "area": r["area"], "area_tc": r.get("area_tc", ""), "rsf": r["rsf"], "atomic_pct": at.get(r["region"], ""),
                         "shift_eV": r["shift_eV"], "background": r["background"], "window": r["window"],
                         "region_flags": r["flags"], "file_flags": "; ".join(s["flags"]), "calibration": s["calibration"]})
    for f in sorted(runs.iterdir()) if runs and runs.is_dir() else []:
        if f.name not in seen and not f.name.startswith("."):
            rows.append({k: "" for k in FIELDS} | {"file": f.name, "file_flags": "skipped: analysis failed, see this item's log"})
    if not rows:
        raise SystemExit(f"no per-file results under {results}")
    files = done
    with out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    apply_style(style)
    fig, ax = plt.subplots()
    for k, f in enumerate(files):
        for c in sorted(f.parent.glob("*.csv")):
            if c.name in ("regions.csv", "atomic_percent.csv"):
                continue
            d = np.genfromtxt(c, delimiter=",", names=True)
            if d.size > 300 and np.median(np.diff(d["binding_energy_eV"])) >= 0.5:  # the survey
                y = d["intensity_cps"] / np.nanmax(d["intensity_cps"])
                ax.plot(d["binding_energy_eV"], y + k, lw=0.7, label=f.parent.name)
                break
    ax.set_xlim(ax.get_xlim()[::-1])
    ax.set_xlabel("Binding energy (eV)")
    ax.set_ylabel("Normalised intensity (offset)")
    ax.set_yticks([])
    ax.legend(frameon=False, fontsize="x-small")
    fig.tight_layout()
    fig.savefig(out_fig, dpi=300)
    plt.close(fig)
    print(f"{len(files)} files, {len(rows)} regions -> {out_csv}")


def selftest():
    be = np.linspace(280, 295, 301)
    peak = 1000 * np.exp(-0.5 * ((be - 285) / 0.5) ** 2)
    step = 200 * np.cumsum(peak) / peak.sum()  # Shirley-type step: background proportional to the area at lower BE
    y = 100 + step + peak
    bg = shirley(be, y)
    area = np.trapezoid(y - bg, be)
    true = np.trapezoid(peak, be)
    assert abs(area / true - 1) < 0.02, (area, true)
    pos, fwhm = main_peak(be, y - bg)
    assert abs(pos - 285) < 0.02 and abs(fwhm - 2.3548 * 0.5) < 0.03, (pos, fwhm)
    assert parse_rsf("C1s=0.278;O 1s=0.78") == {"c1s": 0.278, "o1s": 0.78} and parse_rsf("none") == {}
    print("selftest ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    a = sub.add_parser("analyse")
    a.add_argument("--file", type=Path, required=True)
    a.add_argument("--out", type=Path, required=True)
    a.add_argument("--background", choices=["shirley", "linear"], default="shirley")
    a.add_argument("--calibration", choices=["file", "c1s", "none"], default="file")
    a.add_argument("--c1s-be", type=float, default=284.8)
    a.add_argument("--rsf", default="none")
    a.add_argument("--style", default="nature")
    s = sub.add_parser("summary")
    s.add_argument("--results", type=Path, required=True)
    s.add_argument("--out-csv", type=Path, required=True)
    s.add_argument("--out-figure", type=Path, required=True)
    s.add_argument("--style", default="nature")
    s.add_argument("--runs", type=Path, help="the input folder, to list files that produced no result")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        selftest()
    elif args.cmd == "analyse":
        analyse_or_skip(args.file, args.out, args.background, args.calibration, args.c1s_be, args.rsf, args.style)
    elif args.cmd == "summary":
        summary(args.results, args.out_csv, args.out_figure, args.style, args.runs)
    else:
        ap.error("give a command or --selftest")

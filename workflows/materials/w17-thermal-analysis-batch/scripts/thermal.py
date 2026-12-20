"""Thermal analysis batch steps: DSC and TGA events of one file, then summarise every file.

Readers (chosen from the content, not the extension):
- NETZSCH STA NGB files (`.ngb-ss3`, `.ngb-bs3`, `.ngb-ds3`) through pyngb: raw signals,
  DSC in uV and mass in mg with no baseline (correction) file applied.
- NETZSCH ASCII exports: `#KEY:value` metadata lines, a `##` column header; decimal
  mark and separator from `#DECIMAL` / `#SEPARATOR` when given, else sniffed.
- TA Instruments TRIOS CSV exports: one block of columns per procedure segment, side by
  side, with names and units in two header rows.
- Whitespace tables with a units row in brackets (Mettler-Toledo STARe-style), decimal
  comma or point; a trailing non-numeric line is dropped.

The run is split into heating, cooling and isothermal segments from dT/dt; DSC
events are analysed per heating or cooling segment and TGA on the heating part.

DSC (heat flow in W/g, mW/mg or mW with a sample mass; uV gives temperatures only):
peaks of the endothermic or exothermic signal above a prominence threshold, found on a
lightly smoothed copy (Savitzky-Golay over 0.5 K, at least 5 points; the window is in the
output). Rejected: the flat stretch between two events of the other sign and the overshoot
next to an opposite peak at least twice as strong. Each peak gets a straight baseline
between its limits (walking out past each steepest flank until the slope is below 7 % of
it, then up to one half width more before the peak and as far again after it, for the
thermal-lag tail; never past the flattest point between it and a neighbouring peak, nor
8 half widths from the peak). Peak temperature, baseline end points and the enthalpy (the
time integral of heat flow minus baseline) come from the raw signal; the extrapolated
onset is that baseline crossed with the tangent at the steepest point of the leading edge.
Tg (heating segments): the largest endothermic step that is not a peak; tangents
fitted over 10 K before and after the inflection, Tg = midpoint (half step height).

TGA (mass in % of the first point, or mg converted to %): DTG = -d(mass)/dT from a
Savitzky-Golay filter; each DTG peak above the threshold is a step, bounded by the DTG
minima between steps; per step the DTG peak temperature, the extrapolated onset and
the mass loss; T at 5 % loss and the residue.

Usage:
    thermal.py analyse --file FILE --out DIR [--exo auto|up|down] [--min-prominence-pct 10]
                       [--min-loss-pct 1] [--style nature]
    thermal.py summary --results DIR --out-csv FILE --out-figure FILE [--style nature]
    thermal.py --selftest
"""

import argparse
import csv
import io
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from praxis.core.utils import apply_style
from scipy.signal import find_peaks, peak_widths, savgol_filter

RATE_MIN_K_PER_MIN = 0.5  # |dT/dt| below this is isothermal
SEGMENT_MIN_K = 20.0  # heating or cooling segments shorter than this are ignored
TG_WINDOW_K = 10.0  # tangent length on each side of a Tg inflection
DTG_WINDOW_K = 5.0  # Savitzky-Golay window for DTG and slopes
STEP_UNDER_PEAK = 0.5  # an endotherm after which the signal stays shifted by over half its height sits on a glass transition
DTG_PROMINENCE = 0.05  # TGA steps: DTG peaks with at least 5 % of the largest DTG peak's prominence
START_SKIP_K = 10.0  # peaks this close to the start of a ramp are the start-up transient
TG_MIN_REL = 0.03  # a Tg step must be at least 3 % of the segment's signal range
TG_CLEAR_K = 10.0  # a Tg step must be this far from any peak
DETECT_SMOOTH_K = 0.5  # detection-only Savitzky-Golay window (at least 5 points); values come from the raw signal
LIMIT_CAP_HW = 8.0  # peak limits: at most this many half widths out from the peak
OPPOSITE_RATIO = 2.0  # a peak next to an opposite peak this many times stronger is its ringing, not an event
FLAT_REL = 0.07  # peak limits: the slope has fallen below this fraction of the steepest flank


# ---------- readers ----------

def _num(s: pd.Series, decimal: str) -> pd.Series:
    if decimal == ",":
        s = s.astype(str).str.replace(".", "", regex=False).str.replace(",", ".", regex=False)
    return pd.to_numeric(s, errors="coerce")


def _decode(path: Path) -> str:
    """UTF-16 (instrument exports often are, with a BOM or NUL bytes), UTF-8, else Latin-1 (ANSI)."""
    raw = path.read_bytes()
    if raw[:2] in (b"\xff\xfe", b"\xfe\xff") or raw[:400].count(0) > 100:
        return raw.decode("utf-16")
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        return raw.decode("latin-1")


def read_ngb(path: Path):
    import pyngb

    table = pyngb.read_ngb(str(path))
    df = table.to_pandas()
    md = json.loads(table.schema.metadata[b"file_metadata"])
    units = {f.name: (f.metadata or {}).get(b"units", b"").decode() for f in table.schema}
    cols = {"time_s": df["time"].to_numpy(float), "T": df["sample_temperature"].to_numpy(float)}
    meta = {"reader": f"pyngb {getattr(pyngb, '__version__', '')}".strip(), "instrument": md.get("instrument_model") or md.get("instrument"),
            "sample_mass_mg": md.get("sample_mass"), "notes": ["raw signals: no baseline (correction) file applied"]}
    if "dsc_signal" in df:
        cols["hf"] = df["dsc_signal"].to_numpy(float)
        meta["hf_unit"] = units.get("dsc_signal", "")
    if "mass" in df:
        cols["mass"] = df["mass"].to_numpy(float)
        meta["mass_unit"] = units.get("mass", "mg")
    return cols, meta


def read_netzsch_ascii(text: str):
    meta_lines = {}
    lines = text.splitlines()
    hdr = None
    for i, line in enumerate(lines):
        if line.startswith("##"):
            hdr = i
            break
        if line.startswith("#") and ":" in line:
            k, _, v = line[1:].partition(":")
            meta_lines[k.strip().upper()] = v.strip()
    if hdr is None:
        raise ValueError("NETZSCH export without a ## column header")
    body = "\n".join(lines[hdr + 1 :])
    sep = {"SEMICOLON": ";", "TAB": "\t", "COMMA": ","}.get(meta_lines.get("SEPARATOR", "").upper())
    names = lines[hdr][2:]
    if sep is None:
        sep = ";" if ";" in names else "\t" if "\t" in names else ","
    decimal = {"POINT": ".", "COMMA": ","}.get(meta_lines.get("DECIMAL", "").upper())
    if decimal is None:
        first = next((ln for ln in lines[hdr + 1 :] if ln.strip()), "")
        decimal = "," if re.search(r"\d,\d", first) and sep != "," else "."
    names = [n.strip() for n in names.split(sep)]
    df = pd.read_csv(io.StringIO(body), sep=sep, header=None, names=names, dtype=str, engine="python")
    df = df.apply(lambda c: _num(c, decimal))
    meta = {"reader": "NETZSCH ASCII export", "instrument": meta_lines.get("INSTRUMENT"), "decimal": decimal,
            "separator": {";": "semicolon", "\t": "tab", ",": "comma"}[sep], "notes": []}
    if "SAMPLE MASS /MG" in meta_lines:
        meta["sample_mass_mg"] = float(meta_lines["SAMPLE MASS /MG"].replace(",", "."))
    if "EXO" in meta_lines:
        sign = re.search(r"[-+]?\d+(?:\.\d+)?", meta_lines["EXO"])
        if sign and float(sign.group()) != 0:
            meta["exo_in_file"] = "up" if float(sign.group()) > 0 else "down"
    if "MTYPE" in meta_lines:
        meta["mtype"] = meta_lines["MTYPE"]
    return _columns(df, meta)


def read_trios_csv(text: str):
    rows = list(csv.reader(io.StringIO(text), delimiter=";"))
    hdr = next(i for i, r in enumerate(rows) if any(c.strip().lower() == "temperature" for c in r))
    names, units = rows[hdr], rows[hdr + 1]
    seg_names = rows[hdr - 1] if hdr > 0 else []
    meta = {"reader": "TA Instruments TRIOS CSV export", "notes": []}
    for r in rows[:hdr]:
        if r and r[0].strip().lower() == "instrument name":
            meta["instrument"] = re.sub(r"\s*\(.*\)", "", r[1]).strip()  # drop the network address in brackets
    starts = [i for i, n in enumerate(names) if n.strip().lower() == "time"]
    segments = []
    for k, s in enumerate(starts):
        block = {}
        for j in range(s, starts[k + 1] if k + 1 < len(starts) else len(names)):
            if names[j].strip():
                vals = pd.to_numeric(pd.Series([r[j] if j < len(r) else "" for r in rows[hdr + 2 :]]).str.replace(",", "."),
                                     errors="coerce")
                block[(names[j].strip(), units[j].strip() if j < len(units) else "")] = vals
        bdf = pd.DataFrame({f"{n} /{u}": v for (n, u), v in block.items()})
        bdf = bdf.dropna(subset=[c for c in bdf.columns if re.match(r"(time|temperature) ", c, re.I)])
        bdf["segment_label"] = next((c for c in seg_names[s : s + 3] if c.strip()), f"segment {k + 1}") if seg_names else f"segment {k + 1}"
        segments.append(bdf)
    df = pd.concat(segments, ignore_index=True)
    tcol = next(c for c in df.columns if c.lower().startswith("time "))
    df = df.sort_values(tcol).drop_duplicates(subset=tcol, keep="first")  # each block repeats the previous end time
    cols, meta = _columns(df.drop(columns=["segment_label"]), meta)
    meta["notes"].append(f"{len(segments)} procedure segments side by side, joined in time order")
    return cols, meta


def read_bracket_table(text: str):
    lines = [ln for ln in text.splitlines() if ln.strip()]
    units = re.findall(r"\[([^\]]*)\]", lines[1])
    body = [ln for ln in lines[2:] if re.match(r"^\s*[-+\d]", ln)]
    dropped = len(lines) - 2 - len(body)
    decimal = "," if re.search(r"\d,\d", body[0]) else "."
    data = [ln.split() for ln in body]
    width = min(len(r) for r in data)
    if len(units) != width:
        raise ValueError(f"{len(units)} units for {width} columns: cannot map the columns")
    df = pd.DataFrame([r[:width] for r in data]).apply(lambda c: _num(c, decimal))
    # header names can hold single spaces ("t Heat Flow ..."), so the columns are named from their units;
    # the first temperature column is the sample temperature (Ts before Tr in STARe-style exports)
    names, seen_t = [], False
    for u in units:
        ul = u.lower().replace(" ", "")
        if ul in ("s", "min"):
            names.append(f"time /{u}")
        elif "°c" in ul or ul in ("c", "k"):
            names.append(f"{'reference temperature' if seen_t else 'temperature'} /{u}")
            seen_t = True
        elif re.match(r"(m?w)(g\^-1|/g|/mg)?$", ul) or "wg^-1" in ul:
            names.append(f"heat flow /{'W/g' if ul in ('wg^-1', 'w/g') else u}")
        elif ul in ("mg", "%"):
            names.append(f"mass /{u}")
        else:
            names.append(f"col{len(names)} /{u}")
    df.columns = names
    meta = {"reader": "whitespace table with a units row", "decimal": decimal, "notes": []}
    if dropped:
        meta["notes"].append(f"{dropped} non-numeric line(s) after the data dropped")
    return _columns(df, meta)


def _columns(df: pd.DataFrame, meta: dict):
    """Map named columns to time (s), temperature, heat flow and mass."""

    def find(*pats, exclude=None):
        for p in pats:
            for c in df.columns:
                if re.search(p, c, re.I) and not (exclude and re.search(exclude, c, re.I)):
                    return c
        return None

    tcol = find(r"^ts\b", r"^temp", r"sample temp")
    if tcol is None:
        raise ValueError(f"no temperature column in {list(df.columns)}")
    cols = {"T": df[tcol].to_numpy(float)}
    time_c = find(r"^time", r"^t\s*/")
    if time_c:
        t = df[time_c].to_numpy(float)
        cols["time_s"] = t * 60 if re.search(r"min", time_c, re.I) else t
    hf = find(r"^dsc", r"heat ?flow", exclude=r"sensit")
    if hf:
        cols["hf"] = df[hf].to_numpy(float)
        meta["hf_unit"] = hf.split("/", 1)[-1].strip(" ()") if "/" in hf else ""
    mass = find(r"^mass", r"^tg\b", r"weight")
    if mass:
        cols["mass"] = df[mass].to_numpy(float)
        meta["mass_unit"] = "%" if "%" in mass else "mg"
    meta["columns"] = list(df.columns)
    return cols, meta


def read_any(path: Path):
    if ".ngb" in path.suffix.lower():
        return read_ngb(path)
    text = _decode(path)
    head = text.lstrip()[:2000]
    if head.startswith("#") or head.startswith("##"):
        return read_netzsch_ascii(text)
    if re.search(r"(?im)^filename;", head) or re.search(r"(?im)^instrument name;", head):
        return read_trios_csv(text)
    if re.search(r"\[[^\]]+\]", "\n".join(text.splitlines()[:3])):
        return read_bracket_table(text)
    raise ValueError(f"{path.name}: format not recognised (NETZSCH NGB or ASCII, TRIOS CSV, or a table with a units row)")


# ---------- analysis ----------

def segments(t_s: np.ndarray, T: np.ndarray):
    """Split into heating / cooling / isothermal runs from the smoothed dT/dt (K/min)."""
    win = max(5, min(len(T) // 20 * 2 + 1, 31))
    rate = savgol_filter(np.gradient(T, t_s), win, 2) * 60 if len(T) > win else np.gradient(T, t_s) * 60
    kind = np.where(rate > RATE_MIN_K_PER_MIN, 1, np.where(rate < -RATE_MIN_K_PER_MIN, -1, 0))
    out, start = [], 0
    for i in range(1, len(kind) + 1):
        if i == len(kind) or kind[i] != kind[start]:
            sl = slice(start, i)
            span = float(T[sl].max() - T[sl].min()) if i > start else 0.0
            if kind[start] != 0 and span >= SEGMENT_MIN_K:
                out.append({"kind": "heating" if kind[start] > 0 else "cooling", "slice": sl,
                            # slope of a fit: exported times are rounded, point-wise rates are biased
                            "rate_K_min": float(np.polyfit(t_s[sl], T[sl], 1)[0] * 60),
                            "T_start": float(T[sl][0]), "T_end": float(T[sl][-1])})
            start = i
    return out


def hf_to_w_per_g(hf: np.ndarray, unit: str, mass_mg):
    u = unit.lower().replace(" ", "")
    if u in ("w/g", "mw/mg", "wg^-1", "w·g⁻¹"):
        return hf, "W/g"
    if u == "mw" and mass_mg:
        return hf / mass_mg, "W/g (mW / sample mass)"
    return None, unit or "unknown"


def _sg(y, x, deriv=0):
    step = float(np.median(np.abs(np.diff(x)))) or 1.0
    win = int(round(DTG_WINDOW_K / step)) | 1
    win = max(5, min(win, (len(y) - 1) | 1 if len(y) % 2 == 0 else len(y)))
    if win >= len(y):
        win = len(y) - 1 if len(y) % 2 == 0 else len(y)
    return savgol_filter(y, win, 2, deriv=deriv, delta=step if deriv else 1.0)


def _unique_T(T, *ys, descending=False):
    """Sort by temperature and average points that share one temperature (flat logging steps)."""
    ok = np.isfinite(T)
    for y in ys:
        ok &= np.isfinite(y)
    T = T[ok]
    ys = [y[ok] for y in ys]
    u, inv = np.unique(T, return_inverse=True)
    cnt = np.bincount(inv)
    out = [np.bincount(inv, weights=y) / cnt for y in ys]
    if descending:
        u, out = u[::-1], [y[::-1] for y in out]
    return (u, *out)


def peak_limits(dy, i, lo, hi, ext=(0, 0)):
    """Walk out from peak i past its steepest flank until the slope falls below FLAT_REL of that flank's,
    then up to ext more points (the tail of a sharp melt), never beyond [lo, hi]. Also says whether either walk
    was stopped by [lo, hi] while the slope was still steep."""
    jl = lo + int(np.argmax(dy[lo : i + 1]))
    a = jl
    while a > lo and dy[a] > FLAT_REL * dy[jl]:
        a -= 1
    jr = i + int(np.argmin(dy[i : hi + 1]))
    b = jr
    while b < hi and dy[b] < FLAT_REL * dy[jr]:
        b += 1
    cut = (a == lo and dy[a] > FLAT_REL * dy[jl], b == hi and dy[b] < FLAT_REL * dy[jr])
    return max(lo, a - min(jl - a, ext[0])), min(hi, b + min(b - jr, ext[1])), cut


def _fences(dy, spans, i, lo, hi):
    """Narrow [lo, hi] to the flattest point between peak i and each neighbouring candidate peak."""
    k = [n for n, sp in enumerate(spans) if sp[0] == i][0]
    if k > 0:
        r_prev = spans[k - 1][2]
        s, e = int(np.ceil(r_prev)), int(np.floor(spans[k][1]))
        f = s + int(np.argmin(np.abs(dy[s : e + 1]))) if e > s else (spans[k - 1][0] + i) // 2
        lo = max(lo, f)
    if k < len(spans) - 1:
        l_next = spans[k + 1][1]
        s, e = int(np.ceil(spans[k][2])), int(np.floor(l_next))
        f = s + int(np.argmin(np.abs(dy[s : e + 1]))) if e > s else (spans[k + 1][0] + i) // 2
        hi = min(hi, f)
    return lo, hi


def _gap(y, spans, o_idx, i, tol):
    """True when peak i sits between two opposite peaks and does not rise above the line joining the
    signal just outside them: the stretch between two events, not an event."""
    left, right = o_idx[o_idx < i], o_idx[o_idx > i]
    if not left.size or not right.size:
        return False
    sp = {k[0]: k[1:3] for k in spans}
    (l1, r1), (l2, r2) = sp[int(left.max())], sp[int(right.min())]
    pl = max(0, int(l1 - (r1 - l1)))
    pr = min(len(y) - 1, int(np.ceil(r2 + (r2 - l2))))
    return y[i] <= y[pl] + (y[pr] - y[pl]) * (i - pl) / (pr - pl) + tol


def _light(y, x):
    """Light smoothing for detection and slopes only: quadratic Savitzky-Golay over DETECT_SMOOTH_K, at least 5 points."""
    step = float(np.median(np.abs(np.diff(x)))) or 1.0
    win = max(5, int(round(DETECT_SMOOTH_K / step)) | 1)
    if win >= len(y):
        return np.asarray(y, float).copy(), 1, 0.0
    return savgol_filter(y, win, 2), win, win * step


def dsc_events(T, t_s, hf, endo_sign, min_pct, kind, find_tg=True):
    """Peaks (endo and exo) and Tg on one monotonic segment; T ascending for heating.

    Candidates are found on a lightly smoothed curve; peak temperature, baseline end points and the
    enthalpy come from the raw signal, the onset tangent from the lightly smoothed one."""
    T, t_s, hf = _unique_T(T, t_s, hf, descending=kind == "cooling")
    ls, win, win_K = _light(hf, T)
    half = win // 2
    events = []
    span = float(np.ptp(ls)) or 1.0
    cands = {}
    for sense, sign in (("endo", endo_sign), ("exo", -endo_sign)):
        idx, props = find_peaks(sign * ls, prominence=min_pct / 100 * span, distance=max(2, half))
        hw = peak_widths(sign * ls, idx, rel_height=0.5)[0] / 2 if idx.size else np.array([])
        cands[sense] = (idx, props["prominences"], hw)
    # every candidate's half-height span (for the gap test and the fences between neighbouring events)
    spans = []
    for sense, sign in (("endo", endo_sign), ("exo", -endo_sign)):
        idx = cands[sense][0]
        if idx.size:
            _, _, li_, ri_ = peak_widths(sign * ls, idx, rel_height=0.5)
            spans += [(int(k), float(l_), float(r_), sense) for k, l_, r_ in zip(idx, li_, ri_)]
    kept = []
    for i, l_half, r_half, sense in spans:
        sign = endo_sign if sense == "endo" else -endo_sign
        o_idx, o_prom, o_hw = cands["exo" if sense == "endo" else "endo"]
        p = cands[sense][1][list(cands[sense][0]).index(i)]
        if abs(T[i] - T[0]) < START_SKIP_K:
            continue  # start-up hook of the ramp, not an event
        if _gap(sign * ls, spans, o_idx, i, 0.5 * min_pct / 100 * span):
            continue  # the flat stretch between two events of the other sign, not an event
        if ((np.abs(o_idx - i) <= 3 * o_hw + win) & (o_prom >= OPPOSITE_RATIO * p)).any():
            continue  # overshoot next to a much stronger peak of the other sign
        kept.append((i, l_half, r_half, sense))
    kept.sort()
    dls = np.gradient(ls)  # one slope for all fences, so neighbours share them
    for i, l_half, r_half, sense in kept:
        sign = endo_sign if sense == "endo" else -endo_sign
        y = sign * ls
        o_idx = np.array([k[0] for k in kept if k[3] != sense], int)
        # slopes for the limit walk: smoothed over a third of this peak's width (at least the detection window)
        w_pk = max(win, int(round((r_half - l_half) / 3)) | 1)
        dy = np.gradient(savgol_filter(sign * hf, w_pk, 2) if w_pk < len(hf) else y)  # time order, so cooling walks the same way
        lo = max(0, int(np.floor(i - LIMIT_CAP_HW * (i - l_half))))
        hi = min(len(T) - 1, int(np.ceil(i + LIMIT_CAP_HW * (r_half - i))))
        cap = (lo, hi)
        lo, hi = _fences(dls, kept, i, lo, hi)
        a, b, cut = peak_limits(dy, i, lo, hi, (int(round(i - l_half)), len(T)))  # a thermal-lag tail trails in time
        capped = (cut[0] and lo == cap[0] and lo > 0) or (cut[1] and hi == cap[1] and hi < len(T) - 1)
        shared = (cut[0] and lo != cap[0]) or (cut[1] and hi != cap[1])
        if a < 1 or b > len(T) - 2 or b - a < 5:
            continue
        m = max(3, (b - a) // 4)
        if ((o_idx >= a - m) & (o_idx < i)).any() and ((o_idx > i) & (o_idx <= b + m)).any():
            continue  # the gap between two events of the other sign, not an event
        ya = float(np.mean(hf[max(0, a - half) : a + 1]))  # averaged on the outer side only
        yb = float(np.mean(hf[b : b + half + 1]))
        base = np.interp(T[a : b + 1], [T[a], T[b]], [ya, yb]) if T[b] != T[a] else np.full(b - a + 1, ya)
        net = sign * (hf[a : b + 1] - base)
        ip = max(a, i - half) + int(np.argmax(sign * hf[max(a, i - half) : min(b, i + half) + 1]))
        # leading edge: before the peak in time order; tangent at its steepest point crossed with the baseline
        lead = slice(a, i + 1)
        slope = np.gradient(sign * ls[lead], T[lead])
        j = a + int(np.argmax(np.abs(slope)))
        m_t = np.gradient(ls, T)[j]
        m_b = (yb - ya) / (T[b] - T[a]) if T[b] != T[a] else 0.0
        onset = T[j] - (ls[j] - (ya + m_b * (T[j] - T[a]))) / (m_t - m_b) if m_t != m_b else np.nan
        dh = float(np.trapezoid(net, t_s[a : b + 1])) if t_s is not None else np.nan
        height = float(sign * (hf[ip] - base[ip - a]))
        if find_tg and sense == "endo" and kind == "heating":
            tg = tg_under_peak(T, ls, endo_sign, a, i, b, height)
            if tg:
                events.append(tg)
                continue
        events.append({"type": f"{sense} peak", "T_peak": round(float(T[ip]), 2), "T_onset": round(float(onset), 2),
                       "T_start": round(float(T[a]), 2), "T_end": round(float(T[b]), 2),
                       "dH_J_per_g": round(abs(dh), 3) if np.isfinite(dh) else None, "height": float(f"{height:.4g}"),
                       "note": "; ".join(filter(None, [
                           f"limit capped at {LIMIT_CAP_HW:g} half widths: the event is broader, dH is a lower bound" if capped else "",
                           "runs into a neighbouring peak: split at the flattest point between them, dH approximate" if shared else ""]))})
    if kind == "heating" and find_tg:
        tg = glass_transition(T, ls, endo_sign, events)
        if tg:
            events.append(tg)
    events = sorted(events, key=lambda e: e.get("T_peak") or e.get("Tg_mid"))
    for e1, e2 in zip(events, events[1:]):
        if max(e1["T_start"], e1["T_end"]) > min(e2["T_start"], e2["T_end"]):
            for e in (e1, e2):
                e["note"] = "; ".join(filter(None, [e.get("note"), "overlaps a neighbouring event: limits and dH approximate"]))
    for e in events:
        e["detect_smoothing"] = f"{win} points ({win_K:.2g} K)"
    return events


def _tg_midpoint(T, y, p1, p2, lo, hi):
    """First crossing of y with the line halfway between tangents p1 and p2 in [lo, hi)."""
    mid = (np.polyval(p1, T) + np.polyval(p2, T)) / 2
    cross = np.where(np.diff(np.sign(y[lo:hi] - mid[lo:hi])))[0]
    if not cross.size:
        return None
    k = lo + cross[0]
    return float(T[k] + (T[k + 1] - T[k]) * (mid[k] - y[k]) / ((y[k + 1] - y[k]) - (mid[k + 1] - mid[k])))


def tg_under_peak(T, sm, endo_sign, a, i, b, height):
    """A glass transition with an enthalpy-relaxation peak on its step: tangents 10 K outside the peak."""
    y = endo_sign * sm
    if abs(T[a] - TG_WINDOW_K - T[0]) < START_SKIP_K or (T[a] - TG_WINDOW_K - T[0]) * (T[-1] - T[0]) < 0:
        return None  # the tangent before the step would sit on the start-up hook
    pre = (T >= T[a] - TG_WINDOW_K) & (T < T[a] - 1)
    post = (T > T[b] + 1) & (T <= T[b] + TG_WINDOW_K)
    if pre.sum() < 5 or post.sum() < 5:
        return None
    p1, p2 = np.polyfit(T[pre], y[pre], 1), np.polyfit(T[post], y[post], 1)
    if np.polyval(p2, T[i]) - np.polyval(p1, T[i]) < STEP_UNDER_PEAK * height:
        return None  # the signal returns to its earlier trend: a peak, not a step
    tg = _tg_midpoint(T, y, p1, p2, a, i + 1)
    if tg is None:
        return None
    return {"type": "glass transition", "Tg_mid": round(tg, 2), "T_peak": round(tg, 2), "relaxation_peak": round(float(T[i]), 2),
            "step": float(f"{np.polyval(p2, tg) - np.polyval(p1, tg):.4g}"), "T_start": round(float(T[a]), 2), "T_end": round(float(T[b]), 2),
            "note": "enthalpy-relaxation peak on the step: no enthalpy reported"}


def glass_transition(T, sm, endo_sign, events):
    """Largest endothermic step outside peaks: midpoint between tangents 10 K before and after."""
    d = _sg(endo_sign * sm, T, deriv=1)
    busy = np.zeros(len(T), bool)
    for e in events:
        lo_, hi_ = sorted((e["T_start"], e["T_end"]))
        busy |= (T >= lo_ - TG_CLEAR_K) & (T <= hi_ + TG_CLEAR_K)
    step = float(np.median(np.diff(T)))
    n = int(round(TG_WINDOW_K / step))
    best = None
    for i in find_peaks(np.where(busy, 0, d))[0]:
        if i < 2 * n or i > len(T) - 2 * n:
            continue
        pre, post = slice(i - 2 * n, i - n), slice(i + n, i + 2 * n)
        if busy[pre].any() or busy[post].any():
            continue
        p1, p2 = np.polyfit(T[pre], endo_sign * sm[pre], 1), np.polyfit(T[post], endo_sign * sm[post], 1)
        jump = np.polyval(p2, T[i]) - np.polyval(p1, T[i])
        noise = np.std(endo_sign * sm[pre] - np.polyval(p1, T[pre])) + 1e-12
        if jump > 10 * noise and jump > TG_MIN_REL * np.ptp(sm) and (best is None or jump > best[1]):
            best = (i, jump, p1, p2)
    if best is None:
        return None
    i, jump, p1, p2 = best
    tg = _tg_midpoint(T, endo_sign * sm, p1, p2, i - n, i + n)
    if tg is None:
        return None
    return {"type": "glass transition", "Tg_mid": round(float(tg), 2), "T_peak": round(float(tg), 2), "step": float(f"{jump:.4g}"),
            "T_start": round(float(T[i - n]), 2), "T_end": round(float(T[i + n]), 2)}


def tga_steps(T, mass_pct, min_loss, m0=None):
    """Steps on one heating ramp; total loss, T5% and residue against m0, the mass at the run's first point."""
    T, m = _unique_T(T, mass_pct)
    ms = _sg(m, T)
    dtg = -_sg(m, T, deriv=1)  # %/K, positive for loss
    idx, _ = find_peaks(dtg, prominence=DTG_PROMINENCE * max(dtg.max(), 1e-9), distance=5)
    steps = []
    if idx.size:
        bounds = [0]
        for a, b in zip(idx[:-1], idx[1:]):
            bounds.append(a + int(np.argmin(dtg[a:b])))
        bounds.append(len(T) - 1)
        for k, i in enumerate(idx):
            a, b = bounds[k], bounds[k + 1]
            loss = float(ms[a] - ms[b])
            if loss < min_loss:
                continue
            # extrapolated onset: tangent at the DTG peak crossed with the mass level at the step start
            onset = T[i] - (ms[a] - ms[i]) / dtg[i] if dtg[i] > 0 else np.nan
            steps.append({"T_dtg_peak": round(float(T[i]), 2), "T_onset": round(float(onset), 2),
                          "T_from": round(float(T[a]), 2), "T_to": round(float(T[b]), 2), "mass_loss_pct": round(loss, 3),
                          "dtg_max_pct_per_K": round(float(dtg[i]), 4)})
    m0 = float(ms[0]) if m0 is None else float(m0)
    total = m0 - float(ms[-1])
    t5 = T[np.argmax(ms <= m0 - 5)] if (ms <= m0 - 5).any() else None
    return steps, {"total_loss_pct": round(total, 3), "residue_pct": round(float(ms[-1]), 3),
                   "loss_before_ramp_pct": round(m0 - float(ms[0]), 3),
                   "T_5pct_loss": round(float(t5), 2) if t5 is not None else None,
                   "steps_sum_pct": round(sum(s["mass_loss_pct"] for s in steps), 3)}, (T, ms, dtg)


def analyse(path: Path, out: Path, exo: str, min_pct: float, min_loss: float, style: str):
    out.mkdir(parents=True, exist_ok=True)
    cols, meta = read_any(path)
    flags = list(meta.pop("notes", []))
    T = cols["T"]
    t_s = cols.get("time_s")
    ok = np.isfinite(T) & (np.isfinite(t_s) if t_s is not None else True)
    for k in list(cols):
        cols[k] = cols[k][ok]
    T, t_s = cols["T"], cols.get("time_s")
    if t_s is None:
        raise ValueError(f"{path.name}: no time column; the segments and the enthalpy need time")
    segs = segments(t_s, T)
    if not segs:
        flags.append("no heating or cooling segment of at least 20 K")
    exo_dir = meta.get("exo_in_file") if exo == "auto" and meta.get("exo_in_file") else ("up" if exo == "auto" else exo)
    exo_note = f"exo {exo_dir} ({'from the file' if exo == 'auto' and meta.get('exo_in_file') else 'assumed' if exo == 'auto' else 'input'})"
    if exo == "auto" and not meta.get("exo_in_file") and "hf" in cols:
        flags.append("sign convention not in the file: exo up assumed; check against a known melting peak (endothermic)")
    endo_sign = -1 if exo_dir == "up" else 1

    result = {"file": path.name, **{k: v for k, v in meta.items() if k != "columns"}, "columns": meta.get("columns"),
              "segments": [], "dsc_events": [], "tga": None, "sign_convention": exo_note, "flags": flags}
    dsc_rows = []
    fig_dsc = []
    if "hf" in cols:
        hf, hf_unit = hf_to_w_per_g(cols["hf"], meta.get("hf_unit", ""), meta.get("sample_mass_mg"))
        if hf is None:
            hf = cols["hf"]
            flags.append(f"heat flow in '{meta.get('hf_unit')}': uncalibrated or per-mass unknown; temperatures only, no enthalpy")
        result["hf_unit_used"] = hf_unit
        sta = "mass" in cols and np.ptp(cols["mass"][np.isfinite(cols["mass"])]) > 0
        if sta:
            flags.append("STA run: no Tg search, mass loss shifts the DSC baseline")
        for n, s in enumerate(segs, 1):
            sl = s["slice"]
            seg = {"n": n, **{k: v for k, v in s.items() if k != "slice"}}
            result["segments"].append(seg)
            ev = dsc_events(T[sl], t_s[sl], hf[sl], endo_sign, min_pct, s["kind"], find_tg=not sta)
            for e in ev:
                if hf_unit.startswith("W/g") is False:
                    e["dH_J_per_g"] = None
                dsc_rows.append({"segment": n, "segment_kind": s["kind"], "rate_K_min": round(s["rate_K_min"], 2), **e})
            fig_dsc.append((n, s, T[sl], hf[sl], ev))
    if "mass" in cols and np.isfinite(cols["mass"]).sum() > 20 and np.ptp(cols["mass"][np.isfinite(cols["mass"])]) > 0:
        m = cols["mass"]
        if meta.get("mass_unit") == "mg":
            m0 = meta.get("sample_mass_mg") or m[np.isfinite(m)][0]
            m = 100 * m / m0 if meta.get("sample_mass_mg") is None else 100 * (1 + (m - m[np.isfinite(m)][0]) / m0)
            flags.append("mass in mg: converted to % of the sample mass; no buoyancy (blank) correction applied")
        heat = [s for s in segs if s["kind"] == "heating"]
        if heat:
            sl = max(heat, key=lambda s: s["T_end"] - s["T_start"])["slice"]
            steps, tot, curve = tga_steps(T[sl], m[sl], min_loss, m0=m[np.isfinite(m)][0])
            ramp = tot["total_loss_pct"] - tot["loss_before_ramp_pct"]
            if tot["loss_before_ramp_pct"] > 0.5:
                flags.append(f"{tot['loss_before_ramp_pct']:g} % lost before the heating ramp (drying or isothermal hold): in the total, not in the steps")
            if abs(tot["steps_sum_pct"] - ramp) > max(1.0, 0.1 * ramp):
                flags.append("TGA steps do not add up to the total loss: slow drift or steps below the threshold")
            result["tga"] = {**tot, "steps": steps, "method": "DTG = -dm/dT (Savitzky-Golay, 5 K window); steps bounded by DTG minima; "
                             "onset = tangent at the DTG peak crossed with the mass at the step start; total, T5% and residue "
                             "against the mass at the run's first point"}
            np.savetxt(out / "tga.csv", np.column_stack(curve), delimiter=",", header="T_C,mass_pct,dtg_pct_per_K", comments="", fmt="%.6g")

    with (out / "dsc_events.csv").open("w", newline="") as fh:
        fields = ["segment", "segment_kind", "rate_K_min", "type", "T_onset", "T_peak", "Tg_mid", "relaxation_peak", "T_start",
                  "T_end", "dH_J_per_g", "height", "step", "note"]
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(dsc_rows)
    result["dsc_events"] = dsc_rows
    result["dsc_method"] = ("peaks: scipy find_peaks on a lightly smoothed copy (detect_smoothing per event), prominence >= {:g} % of the "
                            "segment's signal range; straight baseline between the peak limits (slope below {:g} % of the steepest flank, "
                            "plus the thermal-lag tail; split at the flattest point between neighbouring peaks; at most {:g} half widths out); "
                            "peak temperature, baseline ends and dH = time integral of (heat flow - baseline) on the raw signal; onset = "
                            "tangent at the steepest leading-edge point crossed with that baseline. Tg = midpoint between tangents fitted "
                            "10 K before and after the largest endothermic step outside peaks").format(min_pct, 100 * FLAT_REL, LIMIT_CAP_HW)

    apply_style(style)
    panels = len(fig_dsc) + (1 if result["tga"] else 0)
    if panels:
        w, h = plt.rcParams["figure.figsize"]
        fig, axes = plt.subplots(panels, 1, figsize=(w, h * 0.75 * panels + 0.3), squeeze=False)
        axes = axes[:, 0]
        for ax, (n, s, Ts, hs, ev) in zip(axes, fig_dsc):
            ax.plot(Ts, hs, lw=0.7, color="black")
            for e in ev:
                ax.axvline(e.get("T_peak"), lw=0.4, ls=":", color="C1" if "peak" in e["type"] else "C0")
                label = f"Tg {e['Tg_mid']:.1f}" if e["type"] == "glass transition" else f"{e['T_peak']:.1f}"
                ax.annotate(label, (e["T_peak"], ax.get_ylim()[1]), fontsize=5, ha="center", va="top")
            ax.set_ylabel(f"Heat flow ({result.get('hf_unit_used')})\n{'exo up' if exo_dir == 'up' else 'exo down'}", fontsize="x-small")
            ax.set_title(f"segment {n}: {s['kind']} {s['rate_K_min']:+.1f} K/min", fontsize="x-small")
        if result["tga"]:
            ax = axes[-1]
            Tt, ms, dtg = np.loadtxt(out / "tga.csv", delimiter=",", skiprows=1, unpack=True)
            ax.plot(Tt, ms, lw=0.7, color="black")
            ax.set_ylabel("Mass (%)", fontsize="x-small")
            ax2 = ax.twinx()
            ax2.plot(Tt, dtg, lw=0.6, color="C0")
            ax2.set_ylabel("DTG (%/K)", fontsize="x-small", color="C0")
            for st in result["tga"]["steps"]:
                ax.axvline(st["T_dtg_peak"], lw=0.4, ls=":", color="C1")
            ax.set_title("TGA", fontsize="x-small")
        axes[-1].set_xlabel("Temperature (°C)")
        fig.suptitle(path.name, fontsize="small")
        fig.tight_layout()
        fig.savefig(out / "thermal.png", dpi=300)
        fig.savefig(out / "thermal.svg")
        plt.close(fig)
    (out / "summary.json").write_text(json.dumps(result, indent=2, default=float))
    brief = {k: result[k] for k in ("file", "reader", "sign_convention", "flags")}
    brief["events"] = [(e["segment"], e["type"], e.get("T_onset"), e.get("T_peak"), e.get("dH_J_per_g")) for e in dsc_rows]
    brief["tga"] = {k: v for k, v in (result["tga"] or {}).items() if k != "method"}
    print(json.dumps(brief, default=float))


def analyse_or_skip(path: Path, out: Path, *args):
    """Analyse one file; a file that cannot be read becomes a skipped row instead of failing the run."""
    if path.name.startswith(".") or not path.is_file():
        reason = "hidden file" if path.name.startswith(".") else "not a file"
    else:
        try:
            return analyse(path, out, *args)
        except Exception as e:  # noqa: BLE001 - any unreadable file is reported, not fatal
            reason = f"{type(e).__name__}: {e}"
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").write_text(json.dumps({"file": path.name, "skipped": reason}, indent=1))
    print(f"skipped {path.name}: {reason}")


def summary(results: Path, out_csv: Path, out_fig: Path, style: str, runs: Path | None = None):
    dirs = sorted(d for d in results.iterdir() if (d / "summary.json").exists()) if results.is_dir() else []
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    skip = {"reader": None, "instrument": None, "sign": None, "analysis": "", "segment": "", "event": "skipped",
            "T_onset": None, "T_peak_or_Tg": None, "dH_J_per_g": None, "mass_loss_pct": None}
    seen = set()
    for d in dirs:
        s = json.loads((d / "summary.json").read_text())
        seen.add(s["file"])
        if s.get("skipped"):
            rows.append({"file": s["file"], **skip, "flags": s["skipped"]})
            continue
        base = {"file": s["file"], "reader": s.get("reader"), "instrument": s.get("instrument"), "sign": s["sign_convention"],
                "flags": "; ".join(s["flags"])}
        for e in s["dsc_events"]:
            rows.append({**base, "analysis": "DSC", "segment": f"{e['segment']} {e['segment_kind']} {e['rate_K_min']:+.1f} K/min",
                         "event": e["type"], "T_onset": e.get("T_onset"), "T_peak_or_Tg": e.get("Tg_mid") or e.get("T_peak"),
                         "dH_J_per_g": e.get("dH_J_per_g"), "mass_loss_pct": None})
        if s["tga"]:
            for st in s["tga"]["steps"]:
                rows.append({**base, "analysis": "TGA", "segment": "", "event": "mass-loss step", "T_onset": st["T_onset"],
                             "T_peak_or_Tg": st["T_dtg_peak"], "dH_J_per_g": None, "mass_loss_pct": st["mass_loss_pct"]})
            rows.append({**base, "analysis": "TGA", "segment": "", "event": f"total (T5% {s['tga']['T_5pct_loss']})",
                         "T_onset": None, "T_peak_or_Tg": None, "dH_J_per_g": None, "mass_loss_pct": s["tga"]["total_loss_pct"]})
        if not s["dsc_events"] and not s["tga"]:
            rows.append({**base, "analysis": "", "segment": "", "event": "none found", "T_onset": None, "T_peak_or_Tg": None,
                         "dH_J_per_g": None, "mass_loss_pct": None})
    for f in sorted(runs.iterdir()) if runs and runs.is_dir() else []:
        if f.name not in seen and not f.name.startswith("."):
            rows.append({"file": f.name, **skip, "flags": "analysis failed: see this item's log"})
    if not rows:
        raise SystemExit(f"no per-file results under {results}")
    with out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["file", "reader", "instrument", "sign", "flags", "analysis", "segment", "event",
                                           "T_onset", "T_peak_or_Tg", "dH_J_per_g", "mass_loss_pct"])
        w.writeheader()
        w.writerows(rows)
    apply_style(style)
    w_, h_ = plt.rcParams["figure.figsize"]
    fig, ax = plt.subplots(figsize=(w_, h_ * 1.3))
    dirs = [d for d in dirs if not json.loads((d / "summary.json").read_text()).get("skipped")]
    k = 0
    for d in dirs:
        s = json.loads((d / "summary.json").read_text())
        for e in s["dsc_events"]:
            ax.scatter(e.get("Tg_mid") or e["T_peak"], k, s=8, marker="s" if e["type"] == "glass transition" else
                       "v" if e["type"].startswith("endo") else "^", color="C0" if e["segment_kind"] == "heating" else "C1")
        if s["tga"]:
            for st in s["tga"]["steps"]:
                ax.scatter(st["T_dtg_peak"], k, s=8, marker="x", color="C2")
        k += 1
    ax.set_yticks(range(len(dirs)))
    ax.set_yticklabels([d.name[:28] for d in dirs], fontsize=4)
    ax.set_xlabel("Temperature (°C)")
    ax.set_title("▼ endo  ▲ exo  ■ Tg  × TGA step", fontsize=5)
    ax.legend(handles=[plt.Line2D([], [], ls="", marker="o", ms=3, color=c, label=t)
                       for c, t in (("C0", "heating"), ("C1", "cooling"))], fontsize=4, loc="best")
    fig.tight_layout()
    fig.savefig(out_fig, dpi=300)
    plt.close(fig)
    print(f"{len(dirs)} files, {len(rows)} rows -> {out_csv}")


def selftest():
    t = np.arange(0, 1800.0, 1.0)  # s
    T = 20 + t / 6  # 10 K/min
    # endotherm down: melting peak at 200 C, 50 J/g; step (Tg) at 80 C
    peak = 50 / (2.5 * 6 * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((T - 200) / 2.5) ** 2)  # W/g: integral over time = 50 J/g
    hf = -peak - 0.05 / (1 + np.exp(-(T - 80) / 1.0)) + 0.01 * (T - 20) / 300
    ev = dsc_events(T, t, hf, endo_sign=-1, min_pct=10, kind="heating")
    melt = [e for e in ev if e["type"] == "endo peak"]
    tg = [e for e in ev if e["type"] == "glass transition"]
    assert melt and abs(melt[0]["T_peak"] - 200) < 0.5 and abs(melt[0]["dH_J_per_g"] - 50) < 2.5, ev
    assert tg and abs(tg[0]["Tg_mid"] - 80) < 1.0, ev
    mass = 100 - 30 / (1 + np.exp(-(T - 250) / 5))
    steps, tot, _ = tga_steps(T, mass, 1.0)
    assert len(steps) == 1 and abs(steps[0]["mass_loss_pct"] - 30) < 0.5 and abs(steps[0]["T_dtg_peak"] - 250) < 1, steps
    # sharp melts on raw data: a 1 K wide Gaussian and an indium-like peak (1 K linear rise, 0.6 K exponential tail)
    T2 = np.arange(100, 200, 0.05)
    t2 = (T2 - 100) * 6.0
    for kind in ("gauss", "indium"):
        if kind == "gauss":
            y = np.exp(-0.5 * ((T2 - 150) / (1 / 2.3548)) ** 2)
            i = int(np.argmax(np.gradient(y)))
            on = T2[i] - y[i] / np.gradient(y, T2)[i]
        else:
            on = 156.6
            y = np.where(T2 < on, 0, np.where(T2 < on + 1, T2 - on, np.exp(-(T2 - on - 1) / 0.6)))
        y *= 28.5 / np.trapezoid(y, t2)
        ev = dsc_events(T2, t2, -y + 0.002 * (T2 - 100) / 100, endo_sign=-1, min_pct=10, kind="heating", find_tg=False)
        assert len(ev) == 1 and ev[0]["type"] == "endo peak", ev  # no false exotherms around a sharp melt
        assert abs(ev[0]["T_onset"] - on) < 0.2 and abs(ev[0]["dH_J_per_g"] - 28.5) < 0.05 * 28.5, (kind, ev)
    # an exotherm (cold crystallisation) next to a melt: each keeps its own area
    T3 = np.arange(40, 220, 1.0)
    t3 = (T3 - 40) * 6.0

    def g(c, w, a):  # Gaussian of area a J/g at 10 K/min
        return a * np.exp(-0.5 * ((T3 - c) / w) ** 2) / (w * 6 * np.sqrt(2 * np.pi))

    ev = dsc_events(T3, t3, g(110, 4, 35) - g(168, 3, 36) - 0.0003 * (T3 - 40), endo_sign=-1, min_pct=10, kind="heating", find_tg=False)
    cc = [e for e in ev if e["type"] == "exo peak"]
    m = [e for e in ev if e["type"] == "endo peak"]
    assert len(cc) == 1 and len(m) == 1 and abs(cc[0]["dH_J_per_g"] - 35) < 1.5 and abs(m[0]["dH_J_per_g"] - 36) < 1.5, ev
    print("selftest ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    a = sub.add_parser("analyse")
    a.add_argument("--file", type=Path, required=True)
    a.add_argument("--out", type=Path, required=True)
    a.add_argument("--exo", choices=["auto", "up", "down"], default="auto")
    a.add_argument("--min-prominence-pct", type=float, default=10.0)
    a.add_argument("--min-loss-pct", type=float, default=1.0)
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
        analyse_or_skip(args.file, args.out, args.exo, args.min_prominence_pct, args.min_loss_pct, args.style)
    elif args.cmd == "summary":
        summary(args.results, args.out_csv, args.out_figure, args.style, args.runs)
    else:
        ap.error("give a command or --selftest")

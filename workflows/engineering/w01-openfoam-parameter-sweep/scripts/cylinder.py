"""Cylinder-in-channel cases for OpenFOAM: write the cases, then report.

setup     one case per Reynolds number or per mesh level, from a template
          whose system/parameters holds every value the dictionaries read
report    drag, lift, Strouhal number and pressure difference per case,
          checked against the Schaefer-Turek (1996) reference intervals
gci       grid convergence index (Celik et al. 2008) over three mesh levels
selftest  checks the GCI routine against a published worked example

The geometry is fixed: the 2D benchmark of Schaefer and Turek (1996), a
channel 2.2 m x 0.41 m, a cylinder of diameter 0.1 m centred at (0.2, 0.2),
a parabolic inflow and nu = 1e-3 m2/s, so Re = Ubar D / nu. Setup writes
the inflow, mesh counts and probe points for this geometry only; another
case needs its own setup and report.

Wall pressure: p is zeroGradient on the cylinder, so a probe on the wall
returns the first cell's value, a first-order error. The probes sit on
three interior grid points along the stagnation line on each side, read
with cellPoint interpolation, and the report extrapolates them to the wall.
"""

import argparse
import html
import json
import math
import re
import shutil
import sys
from pathlib import Path

D = 0.1
H = 0.41
FLUID_AREA = 2.2 * H - math.pi * (D / 2) ** 2  # 2D domain area, for h = sqrt(A/N)

# Schaefer & Turek (1996), Tables 3 and 4: lower and upper bounds.
REFERENCE = {
    20: {"Cd": (5.57, 5.59), "Cl": (0.0104, 0.0110), "dp": (0.1172, 0.1176)},
    100: {"Cd_max": (3.22, 3.24), "Cl_max": (0.99, 1.01), "St": (0.295, 0.305), "dp": (2.46, 2.50)},
}


# --- setup -------------------------------------------------------------------


def numbers(text: str) -> list[float]:
    values = [float(v) for v in re.split(r"[\s,;]+", text.strip()) if v]
    if not values:
        sys.exit("no values given")
    return values


def set_entry(text: str, key: str, value: str) -> str:
    """Replace `key value;` in an OpenFOAM dictionary, keeping comments."""
    new, n = re.subn(rf"^(\s*{re.escape(key)}\s+)[^;]*;", rf"\g<1>{value};", text, count=1, flags=re.M)
    if n != 1:
        sys.exit(f"entry {key} not found in system/parameters")
    return new


def grading(text: str, level: int) -> tuple[float, float]:
    """First radial cell size at the cylinder and the growth ratio outwards.

    The O-grid spans 0.05 m from the cylinder to the box side along the
    stagnation line, with `level` cells and last/first grading gIn.
    """
    g_in = float(re.search(r"^\s*gIn\s+([^;]+);", text, re.M).group(1))
    q = (1 / g_in) ** (1 / (level - 1))
    return 0.05 * (q - 1) / (q**level - 1), q


def max_delta_t(text: str, level: int, nu: float) -> float:
    # Seen in this flow's test runs (Horus runs cbf01937 and 1f68f1a7): with
    # a larger step, PISO settled on a wrong steady state at Re 20 and 40.
    # Capping nu dt / dr^2 at 1 on the first wall cell gave the reference
    # values (run 018d7ff6). An observation on this case, not a general rule.
    dr_min, _ = grading(text, level)
    return float(f"{dr_min**2 / nu:.3g}")


def probe_points(text: str, level: int) -> tuple[list[float], str]:
    """Wall points and the first three interior grid points on each side."""
    dr_min, q = grading(text, level)
    dist = [dr_min * (q**k - 1) / (q - 1) for k in range(4)]
    front = [(0.15 - d, 0.2, 0.005) for d in dist]
    rear = [(0.25 + d, 0.2, 0.005) for d in dist]
    order = [front[0], rear[0], *front[1:], *rear[1:]]
    return dist, "(" + " ".join(f"({x:.9g} {y:g} {z:g})" for x, y, z in order) + ")"


def wall_value(dist: list[float], vals: list[float]) -> float:
    """Quadratic through three interior points, evaluated at the wall."""
    (d1, d2, d3), (p1, p2, p3) = dist, vals
    return p1 * d2 * d3 / ((d1 - d2) * (d1 - d3)) + p2 * d1 * d3 / ((d2 - d1) * (d2 - d3)) + p3 * d1 * d2 / ((d3 - d1) * (d3 - d2))


def write_case(template: Path, run_script: Path, dest: Path, re_num: float, level: int, conv_time: float, max_co: float, np_: int, delta_t_max: float | None = None) -> dict:
    shutil.copytree(template, dest)
    shutil.copy(run_script, dest / "run_case.sh")
    params = dest / "system" / "parameters"
    text = params.read_text()
    nu = float(re.search(r"^\s*nu\s+([^;]+);", text, re.M).group(1))
    ubar = re_num * nu / D
    um = 1.5 * ubar
    end_time = conv_time * D / ubar
    dt_max = delta_t_max if delta_t_max is not None else max_delta_t(text, level, nu)
    dist, points = probe_points(text, level)
    mesh = {
        "nCyl": level,
        "nRad": level,
        "nLeft": round(level / 2),
        "nBottom": round(level / 2),
        "nTop": round(0.55 * level),
        "nWake": 4 * level,
    }
    entries = {
        "Re": f"{re_num:g}",
        "Ubar": f"{ubar:.10g}",
        "Um": f"{um:.10g}",
        "inletProfile": f"#{{ vector(4*{um:.10g}*pos().y()*({H} - pos().y())/({H}*{H}), 0, 0) #}}",
        "endTime": f"{end_time:.10g}",
        "deltaT": f"{min(1e-4, 0.05 * D / level / um):.3g}",
        "maxCo": f"{max_co:g}",
        "maxDeltaT": f"{dt_max:.3g}",
        "probeDistances": "(" + " ".join(f"{d:.9g}" for d in dist) + ")",
        "probePoints": points,
        **{k: str(v) for k, v in mesh.items()},
    }
    for key, value in entries.items():
        text = set_entry(text, key, value)
    params.write_text(text)
    decomp = dest / "system" / "decomposeParDict"
    decomp.write_text(set_entry(decomp.read_text(), "numberOfSubdomains", str(np_)))
    return {"case": dest.name, "Re": re_num, "level": level, "Ubar": ubar, "end_time": end_time, "max_delta_t": float(entries["maxDeltaT"]), "np": np_}


HALF_DT = "_half_dt"  # suffix of the mesh study's time-step check case


def cmd_setup(a: argparse.Namespace) -> None:
    template = Path(a.case)
    if not (template / "system" / "parameters").is_file():
        sys.exit(f"{template} has no system/parameters")
    if a.np < 1 or a.np > 64:
        sys.exit("cores per case must be between 1 and 64")
    out = Path(a.out_cases)
    out.mkdir(parents=True, exist_ok=True)
    cases = []
    if a.mode == "sweep":
        for re_num in sorted(set(numbers(a.values))):
            if not 1 <= re_num <= 200:
                sys.exit(f"Re {re_num:g} is outside 1-200: the case is laminar and 2D")
            if not 8 <= a.level <= 40:
                sys.exit("mesh level must be 8 to 40 (time grows about as level^4 at low Re)")
            name = f"re_{re_num:g}".replace(".", "p")
            cases.append(write_case(template, Path(a.run_script), out / name, re_num, a.level, a.convective_time, a.max_co, a.np))
    else:
        levels = sorted({int(v) for v in numbers(a.values)})
        if len(levels) < 3:
            sys.exit("give at least three mesh levels")
        if min(levels) < 8 or max(levels) > 48:
            sys.exit("mesh levels must be 8 to 48 cells per quarter cylinder")
        if not 1 <= a.re <= 45:
            sys.exit("the mesh study needs a steady flow: Re 1 to 45")
        # One time step for every level, the finest level's cap, so the GCI
        # sees mesh error only; the finest level also runs at half that step.
        text = (template / "system" / "parameters").read_text()
        nu = float(re.search(r"^\s*nu\s+([^;]+);", text, re.M).group(1))
        dt = max_delta_t(text, levels[-1], nu)
        for level in levels:
            cases.append(write_case(template, Path(a.run_script), out / f"level_{level:03d}", a.re, level, a.convective_time, a.max_co, a.np, dt))
        check = write_case(template, Path(a.run_script), out / f"level_{levels[-1]:03d}{HALF_DT}", a.re, levels[-1], a.convective_time, a.max_co, a.np, dt / 2)
        cases.append({**check, "dt_check": True})
    Path(a.out_setup).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out_setup).write_text(json.dumps({"mode": a.mode, "cases": cases}, indent=2))
    print(json.dumps(cases, indent=2))


# --- reading results ---------------------------------------------------------


def read_table(path: Path) -> tuple[list[str], list[list[float]]]:
    """Columns and rows of an OpenFOAM function object .dat file."""
    header: list[str] = []
    rows: list[list[float]] = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            parts = line[1:].split()
            if parts and parts[0] == "Time":
                header = parts
            continue
        if line.strip():
            rows.append([float(v) for v in line.split()])
    return header, rows


def interp(t: list[float], y: list[float], x: float) -> float:
    for i in range(1, len(t)):
        if t[i] >= x:
            w = (x - t[i - 1]) / (t[i] - t[i - 1]) if t[i] > t[i - 1] else 0.0
            return y[i - 1] + w * (y[i] - y[i - 1])
    return y[-1]


def analyse(run: Path, window: float) -> dict:
    info = dict(line.split("=", 1) for line in (run / "run.txt").read_text().splitlines() if "=" in line)
    params = (run / "parameters").read_text()
    re_num = float(re.search(r"^\s*Re\s+([^;]+);", params, re.M).group(1))
    ubar = float(re.search(r"^\s*Ubar\s+([^;]+);", params, re.M).group(1))
    level = int(re.search(r"^\s*nCyl\s+([^;]+);", params, re.M).group(1))
    end_time = float(re.search(r"^\s*endTime\s+([^;]+);", params, re.M).group(1))
    dist = [float(v) for v in re.search(r"^\s*probeDistances\s+\(([^)]*)\);", params, re.M).group(1).split()]
    row = {
        "case": run.name,
        "Re": re_num,
        "Ubar": ubar,
        "level": level,
        "cells": int(info["cells"]) if info.get("cells") else None,
        "status": info.get("status", "missing"),
        "seconds": int(info.get("seconds") or 0),
        "np": int(info.get("np") or 1),
        "max_non_orthogonality": info.get("max_non_orthogonality") or None,
        "max_skewness": info.get("max_skewness") or None,
    }
    coeff = run / "postProcessing" / "forceCoeffs" / "0" / "coefficient.dat"
    probes = run / "postProcessing" / "pressureProbes" / "0" / "p"
    if row["status"] != "ok" or not coeff.is_file() or not probes.is_file():
        return row
    cols, data = read_table(coeff)
    t = [r[0] for r in data]
    if not t or t[-1] < 0.999 * end_time:
        row["status"] = f"stopped at t = {t[-1] if t else 0:g} s of {end_time:g} s"
        return row
    cd = [r[cols.index("Cd")] for r in data]
    cl = [r[cols.index("Cl")] for r in data]
    _, pdata = read_table(probes)
    tp = [r[0] for r in pdata]
    # Columns: front wall, rear wall, front interior 1-3, rear interior 1-3.
    dp = [wall_value(dist[1:], r[3:6]) - wall_value(dist[1:], r[6:9]) for r in pdata]
    dp_cell = [r[1] - r[2] for r in pdata]
    start = t[-1] - window * (t[-1] - t[0])
    idx = [i for i, ti in enumerate(t) if ti >= start]
    w_cd = [cd[i] for i in idx]
    w_cl = [cl[i] for i in idx]
    swing = max(w_cl) - min(w_cl)
    row["t_end"] = t[-1]
    if swing < 0.01:
        # Steady: final values, and how much Cd still moved over the last 10 %.
        t90 = t[-1] - 0.1 * (t[-1] - t[0])
        row.update(
            regime="steady",
            Cd=cd[-1],
            Cl=cl[-1],
            dp=dp[-1],
            dp_cell=dp_cell[-1],
            Cd_drift=abs(cd[-1] - interp(t, cd, t90)) / abs(cd[-1]),
            Cl_drift=abs(cl[-1] - interp(t, cl, t90)) / abs(cl[-1]) if cl[-1] else None,
            dp_drift=abs(dp[-1] - interp(tp, dp, t90)) / abs(dp[-1]) if dp[-1] else None,
        )
    else:
        # Period from upward crossings of the mean lift; the hysteresis band
        # keeps small wiggles near the mean from counting as extra cycles.
        mean, half = sum(w_cl) / len(w_cl), swing / 2
        ups, armed = [], False
        for i in idx[1:]:
            if cl[i] < mean - 0.25 * half:
                armed = True
            if armed and cl[i - 1] < mean <= cl[i]:
                ups.append(t[i - 1] + (mean - cl[i - 1]) / (cl[i] - cl[i - 1]) * (t[i] - t[i - 1]))
                armed = False
        if len(ups) < 3:
            row.update(regime="unsettled", Cd_mean=sum(w_cd) / len(w_cd))
            return row
        period = (ups[-1] - ups[0]) / (len(ups) - 1)
        full = [i for i in idx if ups[0] <= t[i] <= ups[-1]]  # whole cycles only
        # Schaefer-Turek measure dp half a period after a lift maximum: the
        # last cycle maximum whose half period after it is still recorded.
        maxima = [t[max((i for i in full if a <= t[i] <= b), key=lambda i: cl[i])] for a, b in zip(ups, ups[1:])]
        t0 = next(tm for tm in reversed(maxima) if tm + period / 2 <= tp[-1])
        row.update(
            regime="periodic",
            Cd_mean=sum(cd[i] for i in full) / len(full),
            Cd_max=max(cd[i] for i in full),
            Cl_max=max(cl[i] for i in full),
            Cl_min=min(cl[i] for i in full),
            St=D / period / ubar,
            dp=interp(tp, dp, t0 + period / 2),
            dp_cell=interp(tp, dp_cell, t0 + period / 2),
            periods=len(ups) - 1,
        )
    return row


def reference_checks(row: dict) -> list[dict]:
    ref = REFERENCE.get(round(row["Re"])) if abs(row["Re"] - round(row["Re"])) < 1e-9 else None
    out = []
    for key, (lo, hi) in (ref or {}).items():
        if row.get(key) is None:
            continue
        out.append({"case": row["case"], "quantity": key, "value": row[key], "low": lo, "high": hi, "inside": lo <= row[key] <= hi})
    return out


def run_dirs(root: Path) -> list[Path]:
    return sorted(p for p in root.iterdir() if p.is_dir() and (p / "run.txt").is_file())


def missing_cases(setup: dict, runs: list[Path]) -> list[str]:
    done = {p.name for p in runs}
    return [c["case"] for c in setup["cases"] if c["case"] not in done]


# --- sweep report -------------------------------------------------------------

FIELDS = ["case", "Re", "level", "cells", "status", "regime", "Cd", "Cl", "Cd_mean", "Cd_max", "Cl_max", "Cl_min", "St", "dp", "dp_cell", "Cd_drift", "Cl_drift", "dp_drift", "periods", "seconds", "np", "max_non_orthogonality", "max_skewness"]


def fmt(v) -> str:
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v)


def write_csv(rows: list[dict], path: Path) -> None:
    lines = [",".join(FIELDS)]
    lines += [",".join(fmt(r.get(f)) for f in FIELDS) for r in rows]
    path.write_text("\n".join(lines) + "\n")


def html_table(rows: list[dict], fields: list[str]) -> str:
    head = "".join(f"<th>{html.escape(f)}</th>" for f in fields)
    body = "".join("<tr>" + "".join(f"<td>{html.escape(fmt(r.get(f)))}</td>" for f in fields) + "</tr>" for r in rows)
    return f"<table><tr>{head}</tr>{body}</table>"


STYLE = "body{font-family:sans-serif;max-width:1000px;margin:2em auto}table{border-collapse:collapse;margin:1em 0}td,th{border:1px solid #ccc;padding:4px 8px;text-align:right}img{max-width:100%}"


def cmd_report(a: argparse.Namespace) -> None:
    import matplotlib.pyplot as plt

    setup = json.loads(Path(a.setup).read_text())
    runs = run_dirs(Path(a.runs))
    rows = [analyse(r, a.window) for r in runs]
    rows.sort(key=lambda r: r["Re"])
    missing = missing_cases(setup, runs)
    checks = [c for r in rows for c in reference_checks(r)]
    for p in (a.out_csv, a.out_json, a.out_png, a.out_html):
        Path(p).parent.mkdir(parents=True, exist_ok=True)
    write_csv(rows, Path(a.out_csv))
    Path(a.out_json).write_text(json.dumps({"cases": rows, "reference_checks": checks, "missing_cases": missing}, indent=2))

    ok = [r for r in rows if r.get("regime")]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
    re_ = [r["Re"] for r in ok]
    cd = [r.get("Cd", r.get("Cd_mean")) for r in ok]
    axes[0].plot(re_, cd, "o-", label="Cd (steady, or mean)")
    per = [r for r in ok if r["regime"] == "periodic"]
    if per:
        axes[0].plot([r["Re"] for r in per], [r["Cd_max"] for r in per], "s--", label="Cd max")
        axes[1].plot([r["Re"] for r in per], [r["St"] for r in per], "o-")
    axes[0].set(xlabel="Re", ylabel="drag coefficient", title="Drag")
    axes[0].legend()
    axes[1].set(xlabel="Re", ylabel="St = f D / Ubar", title="Shedding frequency")
    for r in runs:
        coeff = r / "postProcessing" / "forceCoeffs" / "0" / "coefficient.dat"
        if coeff.is_file():
            cols, data = read_table(coeff)
            ubar = next((x["Ubar"] for x in rows if x["case"] == r.name), None)
            if data and ubar:
                axes[2].plot([d[0] * ubar / D for d in data], [d[cols.index("Cl")] for d in data], lw=0.8, label=r.name)
    axes[2].set(xlabel="t Ubar / D", ylabel="lift coefficient", title="Lift history", ylim=(-1.5, 1.5))
    axes[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(a.out_png, dpi=120)

    parts = [f"<html><head><meta charset='utf-8'><title>OpenFOAM parameter sweep</title><style>{STYLE}</style></head><body>"]
    parts.append("<h1>OpenFOAM parameter sweep: flow past a cylinder in a channel</h1>")
    parts.append(html_table(rows, ["case", "Re", "cells", "status", "regime", "Cd", "Cl", "Cd_mean", "Cd_max", "Cl_max", "St", "dp", "dp_cell", "seconds"]))
    parts.append("<p>dp: wall pressures extrapolated from three interior points on each side. dp_cell: the value at the wall points, which is the first cell's value (first order).</p>")
    if checks:
        parts.append("<h2>Against Schaefer and Turek (1996)</h2>")
        parts.append("<p>A guide, not a pass mark: at Re 100 the FEATFLOW level-6 Cl max, 0.9859, is itself outside the 1996 interval.</p>")
        parts.append(html_table(checks, ["case", "quantity", "value", "low", "high", "inside"]))
    if missing:
        parts.append(f"<p>Cases without results: {html.escape(', '.join(missing))}</p>")
    parts.append(f"<img src='data:image/png;base64,{png_b64(a.out_png)}'>")
    parts.append("</body></html>")
    Path(a.out_html).write_text("\n".join(parts))
    print(Path(a.out_csv).read_text())
    print(json.dumps(checks, indent=2))


def png_b64(path: str) -> str:
    import base64

    return base64.b64encode(Path(path).read_bytes()).decode()


# --- grid convergence index ---------------------------------------------------


FORMAL_ORDER = 2  # backward in time, linear and linearUpwind in space


def gci(h: tuple[float, float, float], phi: tuple[float, float, float], noise: float = 0.0, fs: float = 1.25) -> dict:
    """Celik et al. (2008) procedure; h and phi ordered fine, medium, coarse.

    `noise` is how much the quantity still moves at the end of a run
    (absolute); the notes that use it and the order band are house rules,
    not part of the published procedure.
    """
    h1, h2, h3 = h
    f1, f2, f3 = phi
    r21, r32 = h2 / h1, h3 / h2
    e21, e32 = f2 - f1, f3 - f2
    out = {"r21": r21, "r32": r32, "phi1": f1, "phi2": f2, "phi3": f3}
    notes = []
    if e21 == 0 or e32 == 0 or abs(e21) < 1e-12 * abs(f1) or abs(e32) < 1e-12 * abs(f1):
        out["note"] = "two levels agree to round-off: order not resolvable"
        return out
    out["R"] = e21 / e32  # Celik: 0 < R < 1 monotonic, R < 0 oscillatory, R > 1 divergent
    if noise and max(abs(e21), abs(e32)) < 10 * noise:
        notes.append("level differences under 10x the remaining drift (house rule): order not resolvable")
    if out["R"] > 1:
        out["note"] = "; ".join(notes + ["divergent: the change grows with refinement, no order or GCI"])
        return out
    s = 1.0 if e32 / e21 > 0 else -1.0
    p = abs(math.log(abs(e32 / e21))) / math.log(r21)
    for _ in range(200):  # fixed-point iteration, first term as the initial guess
        q = math.log((r21**p - s) / (r32**p - s))
        p_new = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
        if abs(p_new - p) < 1e-10:
            p = p_new
            break
        p = p_new
    phi_ext = (r21**p * f1 - f2) / (r21**p - 1)
    ea21 = abs((f1 - f2) / f1)
    ea32 = abs((f2 - f3) / f2)
    gci21 = fs * ea21 / (r21**p - 1)
    gci32 = fs * ea32 / (r32**p - 1)
    if not FORMAL_ORDER - 1 <= p <= FORMAL_ORDER + 1:
        notes.append(f"p outside {FORMAL_ORDER - 1}-{FORMAL_ORDER + 1} (formal order {FORMAL_ORDER}, house rule): not asymptotic, or another error source")
    if s < 0:
        notes.append("oscillatory convergence")
    out.update(
        p=p,
        oscillatory=s < 0,
        phi_ext=phi_ext,
        e_a21=ea21,
        e_ext21=abs((phi_ext - f1) / phi_ext),
        GCI_fine=gci21,
        GCI_coarse=gci32,
        asymptotic_ratio=gci32 / (r21**p * gci21),
        band=(f1 - gci21 * abs(f1), f1 + gci21 * abs(f1)),
    )
    if notes:
        out["note"] = "; ".join(notes)
    return out


def cmd_gci(a: argparse.Namespace) -> None:
    import matplotlib.pyplot as plt

    setup = json.loads(Path(a.setup).read_text())
    runs = run_dirs(Path(a.runs))
    rows = [analyse(r, a.window) for r in runs]
    missing = missing_cases(setup, runs)
    for r in rows:
        if r.get("cells"):
            r["h"] = math.sqrt(FLUID_AREA / r["cells"])
    check = next((r for r in rows if r["case"].endswith(HALF_DT)), None)
    levels = [r for r in rows if r is not check]
    good = sorted((r for r in levels if r.get("regime") == "steady" and r.get("cells")), key=lambda r: -r["cells"])
    for p in (a.out_csv, a.out_json, a.out_png, a.out_html):
        Path(p).parent.mkdir(parents=True, exist_ok=True)
    write_csv(sorted(rows, key=lambda r: (r["level"], r["case"])), Path(a.out_csv))
    results = {}
    dt_check = {}
    if len(good) >= 3:
        fine3 = good[:3]
        h = tuple(r["h"] for r in fine3)
        for key in ("Cd", "Cl", "dp"):
            noise = max((r.get(f"{key}_drift") or 0) * abs(r[key]) for r in fine3)
            results[key] = gci(h, tuple(r[key] for r in fine3), noise)
            ref = REFERENCE.get(round(fine3[0]["Re"]), {}).get(key)
            if ref:
                results[key]["reference"] = ref
        # Time-step check on the finest level: the same mesh at half the step.
        if check and check.get("regime") == "steady" and check["level"] == fine3[0]["level"]:
            for key in ("Cd", "Cl", "dp"):
                full, half = fine3[0][key], check[key]
                dt_check[key] = {"dt": full, "half_dt": half, "change": abs(half - full) / abs(full)}
                g = results[key]
                if abs(half - full) >= abs(g["phi2"] - g["phi1"]):
                    g["note"] = "; ".join(filter(None, [g.get("note"), "halving the time step moves it as much as the last refinement: the GCI mixes in time-step error"]))
    unsteady = [r["case"] for r in rows if r.get("regime") not in (None, "steady")]
    Path(a.out_json).write_text(json.dumps({"cases": rows, "gci": results, "time_step_check": dt_check, "missing_cases": missing, "not_steady": unsteady}, indent=2))

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
    for ax, key, label in zip(axes, ("Cd", "Cl", "dp"), ("drag coefficient", "lift coefficient", "pressure difference (Pa)")):
        pts = sorted((r["h"], r[key]) for r in good)
        ax.plot([p[0] for p in pts], [p[1] for p in pts], "o-", label="levels")
        g = results.get(key, {})
        if "phi_ext" in g:
            ax.plot([0], [g["phi_ext"]], "k*", ms=10, label=f"extrapolated, p = {g['p']:.2f}")
            ax.errorbar([pts[0][0]], [g["phi1"]], yerr=[g["GCI_fine"] * abs(g["phi1"])], fmt="none", ecolor="C3", capsize=4, label=f"GCI fine {100 * g['GCI_fine']:.2f} %")
        if key in dt_check:
            ax.plot([pts[0][0]], [dt_check[key]["half_dt"]], "C1x", ms=9, label="finest level, half the time step")
        if g.get("reference"):
            ax.axhspan(*g["reference"], color="C2", alpha=0.25, label="Schaefer-Turek interval")
        ax.set(xlabel="h = sqrt(A / N) (m)", ylabel=label, xlim=(0, None))
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(a.out_png, dpi=120)

    gci_rows = [
        {"quantity": k, **{f: v[f] for f in ("phi1", "phi2", "phi3", "r21", "r32", "R", "p", "phi_ext", "e_a21", "e_ext21", "GCI_fine", "GCI_coarse", "asymptotic_ratio") if f in v}, "note": v.get("note", "")}
        for k, v in results.items()
    ]
    parts = [f"<html><head><meta charset='utf-8'><title>OpenFOAM mesh convergence</title><style>{STYLE}</style></head><body>"]
    parts.append("<h1>OpenFOAM mesh convergence: grid convergence index</h1>")
    parts.append(html_table(sorted(rows, key=lambda r: (r["level"], r["case"])), ["case", "level", "cells", "h", "status", "regime", "Cd", "Cl", "dp", "dp_cell", "Cd_drift", "seconds"]))
    if gci_rows:
        parts.append(html_table(gci_rows, ["quantity", "phi1", "phi2", "phi3", "r21", "r32", "R", "p", "phi_ext", "e_a21", "e_ext21", "GCI_fine", "GCI_coarse", "asymptotic_ratio", "note"]))
    else:
        parts.append("<p>Fewer than three steady levels finished: no GCI.</p>")
    if dt_check:
        parts.append("<h2>Time-step check on the finest level</h2>")
        parts.append(html_table([{"quantity": k, **v} for k, v in dt_check.items()], ["quantity", "dt", "half_dt", "change"]))
    if missing or unsteady:
        parts.append(f"<p>Left out: {html.escape(', '.join(missing + unsteady))}</p>")
    parts.append(f"<img src='data:image/png;base64,{png_b64(a.out_png)}'>")
    parts.append("</body></html>")
    Path(a.out_html).write_text("\n".join(parts))
    print(json.dumps({"gci": results, "time_step_check": dt_check}, indent=2))


def cmd_selftest(_: argparse.Namespace) -> None:
    # NASA GRC "Examining Spatial (Grid) Convergence" worked example: r = 2,
    # p = 1.786170, GCI12 = 0.103083 %, GCI23 = 0.356249 %.
    g = gci((1.0, 2.0, 4.0), (0.97050, 0.96854, 0.96178))
    assert abs(g["p"] - 1.786170) < 1e-5, g
    assert abs(100 * g["GCI_fine"] - 0.103083) < 1e-4, g
    assert abs(100 * g["GCI_coarse"] - 0.356249) < 1e-4, g
    # The wall extrapolation is exact for a quadratic.
    assert abs(wall_value([1.0, 2.5, 4.5], [3 + 2 * d - d * d for d in (1.0, 2.5, 4.5)]) - 3) < 1e-12
    # Levels within the drift: still reports R, flags the order as unresolved.
    flat = gci((1.0, 1.5, 2.25), (5.5787, 5.5776, 5.5773), noise=1e-3)
    assert "not resolvable" in flat["note"] and "R" in flat, flat
    print("selftest ok", json.dumps(g))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("setup")
    s.add_argument("--mode", choices=["sweep", "levels"], required=True)
    s.add_argument("--case", required=True)
    s.add_argument("--run-script", required=True)
    s.add_argument("--values", required=True, help="Reynolds numbers (sweep) or mesh levels (levels)")
    s.add_argument("--level", type=int, default=24, help="mesh level of a sweep")
    s.add_argument("--re", type=float, default=20, help="Reynolds number of a mesh study")
    s.add_argument("--convective-time", type=float, required=True)
    s.add_argument("--max-co", type=float, required=True)
    s.add_argument("--np", type=int, default=1)
    s.add_argument("--out-cases", required=True)
    s.add_argument("--out-setup", required=True)
    for name in ("report", "gci"):
        r = sub.add_parser(name)
        r.add_argument("--setup", required=True)
        r.add_argument("--runs", required=True)
        r.add_argument("--window", type=float, default=1 / 3, help="fraction of the run the statistics use")
        for o in ("csv", "json", "png", "html"):
            r.add_argument(f"--out-{o}", required=True)
    sub.add_parser("selftest")
    a = ap.parse_args()
    {"setup": cmd_setup, "report": cmd_report, "gci": cmd_gci, "selftest": cmd_selftest}[a.cmd](a)


if __name__ == "__main__":
    main()

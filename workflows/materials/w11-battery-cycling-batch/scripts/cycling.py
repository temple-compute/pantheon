"""Battery cycling batch steps: analyse one Bio-Logic .mpr cell file, then summarise every cell.

The .mpr file is read with praxis load_data (galvani underneath). Each
half-cycle's capacity is the largest |Q charge/discharge| EC-Lab records in
it; half-cycles that end far short of the others are dropped as incomplete.

Cycles pair each half-cycle of the cell's first direction with the next one
of the opposite direction. A cathode or full cell starts with a charge; an
anode or other half-cell against Li or Na metal starts with a discharge.
praxis analyse_cycle_summary computes CE as discharge / charge, so the first
half-cycle goes in as "charge" and the second as "discharge": CE is then the
charge recovered over the charge put in, and fade and retention follow the
second (reversible) half-cycle in both cases.

Usage:
    cycling.py analyse --cell FILE --out DIR [--eol-pct 80] [--skip-formation 1] [--style nature]
    cycling.py summary --results DIR --out-csv FILE --out-figure FILE [--eol-pct 80] [--style nature]
    cycling.py --selftest
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from praxis.core.loader import load_data
from praxis.core.utils import apply_style
from praxis.techniques.battery_cycling import analyse_cycle_summary, compute_dqdv

Q = "Q charge/discharge/mA.h"
INCOMPLETE = 0.5  # a half-cycle below half the median of its direction is cut short
DQDV_STEP_V = 0.005  # uniform voltage grid for dQ/dV; raw EC-Lab points are uneven in V


def current_column(df: pd.DataFrame) -> str:
    # measured current first; control/V/mA holds volts during CV steps of MB files, so it comes last
    for c in ("I/mA", "<I>/mA", "control/V/mA"):
        if c in df.columns:
            return c
    raise ValueError(f"No current column in {list(df.columns)}")


def half_cycles(df: pd.DataFrame) -> pd.DataFrame:
    """One row per half-cycle: index, sign (+1 charge, -1 discharge), capacity (mAh), points."""
    cur = current_column(df)
    rows = []
    for hc, g in df.groupby("half cycle", sort=True):
        live = g[g[cur].abs() > 0]
        if live.empty:
            continue  # rest only
        rows.append({"half_cycle": int(hc), "sign": int(np.sign(live[cur].median())),
                     "capacity_mAh": float(g[Q].abs().max()), "points": int(len(g))})
    hcs = pd.DataFrame(rows)
    if hcs.empty:
        raise ValueError("No half-cycle with current")
    keep = np.ones(len(hcs), dtype=bool)
    for s in (1, -1):
        m = hcs["sign"] == s
        med = hcs.loc[m, "capacity_mAh"].median()
        keep &= ~(m & (hcs["capacity_mAh"] < INCOMPLETE * med) & (hcs.index == hcs.index[-1]))
    return hcs[keep].reset_index(drop=True)


def pair_cycles(hcs: pd.DataFrame) -> pd.DataFrame:
    """Pair each first-direction half-cycle with the next opposite one."""
    first = int(hcs["sign"].iloc[0])
    cycles, pending = [], None
    for _, r in hcs.iterrows():
        if r["sign"] == first:
            pending = r
        elif pending is not None:
            cycles.append({"cycle": len(cycles) + 1, "q_first": pending["capacity_mAh"],
                           "q_second": r["capacity_mAh"], "hc_first": int(pending["half_cycle"]),
                           "hc_second": int(r["half_cycle"])})
            pending = None
    return pd.DataFrame(cycles), first


def cycle_life(retention_pct: np.ndarray, cycles: np.ndarray, eol_pct: float):
    below = np.nonzero(retention_pct < eol_pct)[0]
    return int(cycles[below[0]]) if below.size else None


def dqdv_curve(df: pd.DataFrame, hc: int):
    g = df[df["half cycle"] == hc]
    g = g[g[current_column(df)].abs() > 0]  # rest points relax V at constant Q and give false spikes
    v, q = g["Ewe/V"].to_numpy(), g[Q].abs().to_numpy()
    inner = (q > 0.02 * q.max()) & (q < 0.98 * q.max())  # drop the end-of-step tails (IR jump, voltage limit)
    v, q = v[inner], q[inner]
    if v.size < 12:
        return None
    order = np.argsort(v)
    v, q = v[order], q[order]
    grid = np.arange(v.min(), v.max(), DQDV_STEP_V)
    if grid.size < 12:
        return None
    # Capacity is monotonic in time, not in V (relaxation); keep the running max on the sorted grid.
    qg = np.interp(grid, v, np.maximum.accumulate(q) if np.median(np.diff(q)) >= 0 else q)
    return compute_dqdv(grid, qg, smoothing_window=5, min_peak_prominence=0.0)


def analyse(cell: Path, out: Path, eol_pct: float, skip: int, style: str):
    df = load_data(cell)
    for col in ("half cycle", Q, "Ewe/V"):
        if col not in df.columns:
            sys.exit(f"{cell.name}: no '{col}' column; export the GCPL or MB data, not a CV or PEIS file")
    hcs = half_cycles(df)
    cyc, first = pair_cycles(hcs)
    if cyc.empty:
        sys.exit(f"{cell.name}: no complete charge-discharge cycle")
    # praxis: CE = discharge/charge; see the module docstring for why first -> charge.
    res = analyse_cycle_summary(cyc["cycle"], cyc["q_first"], cyc["q_second"], skip_formation=bool(skip))
    cyc["ce_pct"] = [m.coulombic_efficiency for m in res.cycles]
    ref_idx = 1 if (skip and len(cyc) > 1) else 0
    ref = float(cyc["q_second"].iloc[ref_idx])
    cyc["retention_pct"] = 100.0 * cyc["q_second"] / ref
    after = cyc.iloc[ref_idx:]
    life = cycle_life(after["retention_pct"].to_numpy(), after["cycle"].to_numpy(), eol_pct)
    summary = {
        "cell": cell.name,
        "first_step": "charge" if first > 0 else "discharge",
        "cycles": int(len(cyc)),
        "first_cycle_ce_pct": round(float(cyc["ce_pct"].iloc[0]), 2),
        "reference_cycle": int(cyc["cycle"].iloc[ref_idx]),
        "reference_capacity_mAh": round(ref, 4),
        "final_capacity_mAh": round(float(cyc["q_second"].iloc[-1]), 4),
        "retention_pct": round(float(res.capacity_retention_pct), 2),
        "fade_pct_per_cycle": round(float(res.capacity_fade_pct_per_cycle), 4),
        "mean_ce_pct": round(float(res.mean_coulombic_efficiency), 3),
        "eol_pct": eol_pct,
        "cycle_life": life,
        "cycle_life_note": "reached" if life else f"not reached in {len(cyc)} cycles",
        "dropped_half_cycles": int(df.loc[df[current_column(df)].abs() > 0, "half cycle"].nunique() - len(hcs)),
    }
    out.mkdir(parents=True, exist_ok=True)
    cyc.round(5).to_csv(out / "cycles.csv", index=False)
    (out / "summary.json").write_text(json.dumps(summary, indent=2))

    apply_style(style)
    fig, (ax1, ax3) = plt.subplots(1, 2, figsize=(7.0, 2.6))
    ax1.plot(cyc["cycle"], cyc["q_second"], "o", ms=2, label="Reversible capacity")
    ax1.axhline(ref * eol_pct / 100, ls="--", lw=0.6, color="0.5")
    ax1.set_xlabel("Cycle")
    ax1.set_ylabel("Capacity (mAh)")
    ax2 = ax1.twinx()
    ax2.plot(cyc["cycle"], cyc["ce_pct"], "s", ms=1.5, color="C1")
    ax2.set_ylabel("Coulombic efficiency (%)")
    ax2.set_ylim(max(0, float(cyc["ce_pct"].iloc[ref_idx:].min()) - 5), 105)
    picks = sorted({int(cyc["cycle"].iloc[ref_idx]), int(cyc["cycle"].iloc[len(cyc) // 2]), int(cyc["cycle"].iloc[-1])})
    for c in picks:
        row = cyc[cyc["cycle"] == c].iloc[0]
        d = dqdv_curve(df, int(row["hc_second"]))
        if d is not None:
            ax3.plot(d.voltage, d.dqdv, lw=0.6, label=f"cycle {c}")
    ax3.set_xlabel("Voltage (V)")
    ax3.set_ylabel("dQ/dV (mAh/V)")
    ax3.legend(frameon=False)
    fig.suptitle(cell.stem, fontsize=6)
    fig.tight_layout()
    fig.savefig(out / "cycling.png", bbox_inches="tight")
    fig.savefig(out / "cycling.svg", bbox_inches="tight")
    plt.close(fig)
    print(json.dumps(summary))


def summary(results: Path, out_csv: Path, out_fig: Path, eol_pct: float, style: str):
    dirs = sorted((p.parent for p in results.glob("*/summary.json")), key=lambda d: d.name)
    if not dirs:
        sys.exit(f"No summary.json under {results}")
    rows = [json.loads((d / "summary.json").read_text()) for d in dirs]
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    apply_style(style)
    fig, ax = plt.subplots()
    for d, s in zip(dirs, rows):
        cyc = pd.read_csv(d / "cycles.csv")
        ax.plot(cyc["cycle"], cyc["retention_pct"], "o-", ms=1.5, lw=0.5, label=Path(s["cell"]).stem[:28])
    ax.axhline(eol_pct, ls="--", lw=0.6, color="0.5")
    ax.set_xlabel("Cycle")
    ax.set_ylabel("Capacity retention (%)")
    ax.legend(frameon=False, fontsize=4)
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig, bbox_inches="tight")
    plt.close(fig)


def selftest():
    # Discharge-first half-cell: 1.8 mAh in, then 1.0 out each cycle with 1% fade per cycle.
    sign, cap = [], []
    for n in range(10):
        sign += [-1, 1]
        cap += [1.8 if n == 0 else 1.01 * (0.99**n), 1.0 * (0.99**n)]
    hcs = pd.DataFrame({"half_cycle": range(20), "sign": sign, "capacity_mAh": cap, "points": 10})
    cyc, first = pair_cycles(hcs)
    assert first == -1 and len(cyc) == 10
    res = analyse_cycle_summary(cyc["cycle"], cyc["q_first"], cyc["q_second"], skip_formation=True)
    assert abs(res.cycles[0].coulombic_efficiency - 100 / 1.8) < 1e-6
    assert abs(res.cycles[3].coulombic_efficiency - 100 / 1.01) < 1e-6  # below 100 %, not inverted
    ret = 100 * cyc["q_second"].to_numpy() / cyc["q_second"].iloc[1]
    assert cycle_life(ret[1:], cyc["cycle"].to_numpy()[1:], 95.0) == 8  # cycle n keeps 0.99^(n-2): 95.1 % at 7, 94.1 % at 8
    print("selftest ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", nargs="?", choices=["analyse", "summary"])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--cell", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--eol-pct", type=float, default=80.0)
    ap.add_argument("--skip-formation", type=lambda v: int(float(v)), default=1)
    ap.add_argument("--style", default="nature")
    ap.add_argument("--results", type=Path)
    ap.add_argument("--out-csv", type=Path)
    ap.add_argument("--out-figure", type=Path)
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.cmd == "analyse":
        analyse(a.cell, a.out, a.eol_pct, a.skip_formation, a.style)
    elif a.cmd == "summary":
        summary(a.results, a.out_csv, a.out_figure, a.eol_pct, a.style)
    else:
        ap.error("give a command or --selftest")

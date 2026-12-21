"""NAMD Run Report: read many NAMD runs from their logs (and trajectories).

route    stage every run folder (or loose log file) and list the rejected ones
analyse  one run: energy traces, equilibration numbers, speed, warnings and,
         with a topology and DCD, RMSD, RMSF and radius of gyration
summary  one table and one HTML report over all runs
"""

import argparse
import base64
import csv
import gzip
import html
import json
import os
import re
import shutil
import traceback
from pathlib import Path

LOG_SUFFIXES = (".log", ".out", ".log.gz", ".out.gz")
TOPOLOGY_SUFFIXES = (".psf", ".pdb")
TRACES = ["TEMP", "PRESSURE", "VOLUME", "POTENTIAL", "TOTAL"]
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"


def natural_key(p: Path) -> list:
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", p.name)]


def is_log(p: Path) -> bool:
    # A Slurm job's own slurm-*.out repeats the NAMD log; reading it too would double the run.
    name = p.name.lower()
    return p.is_file() and name.endswith(LOG_SUFFIXES) and not name.startswith("slurm-")


def safe_name(name: str) -> str:
    for suffix in LOG_SUFFIXES:
        if name.lower().endswith(suffix):
            name = name[: -len(suffix)]
    return re.sub(r"[^A-Za-z0-9_.-]", "_", name).strip("._") or "run"


def place(src: Path, dst: Path) -> None:
    # A hard link costs no space for large DCDs; copy across file systems.
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


# --- route -----------------------------------------------------------------


def route(a: argparse.Namespace) -> None:
    shutil.rmtree(a.out, ignore_errors=True)  # the map takes every entry here as a run
    a.out.mkdir(parents=True)
    staged, rejected = [], []
    for entry in sorted(a.runs.iterdir(), key=natural_key):
        if entry.name.startswith("."):
            continue
        name = safe_name(entry.name)
        if entry.is_dir():
            files = sorted((p for p in entry.rglob("*") if p.is_file()), key=natural_key)
        elif is_log(entry):
            files = [entry]
        else:
            rejected.append({"run": name, "reason": "not a folder or a NAMD log file"})
            continue
        logs = [p for p in files if is_log(p)]
        dcds = [p for p in files if p.suffix.lower() == ".dcd"]
        tops = [p for p in files if p.suffix.lower() in TOPOLOGY_SUFFIXES]
        if not logs and not (dcds and tops):
            rejected.append(
                {"run": name, "reason": "no NAMD log (.log/.out, optionally .gz) and no topology plus DCD"}
            )
            continue
        if name in staged:
            rejected.append({"run": name, "reason": "duplicate run name"})
            continue
        dest = a.out / name
        dest.mkdir()
        for p in logs + dcds + tops:
            rel = "__".join(p.relative_to(entry).parts) if entry.is_dir() else p.name
            place(p, dest / rel)
        staged.append(name)
        print(f"{name}: {len(logs)} log files, {len(dcds)} DCD, {len(tops)} topology")
    if not staged:
        raise SystemExit("no NAMD runs found: " + "; ".join(f"{r['run']}: {r['reason']}" for r in rejected))
    a.route.parent.mkdir(parents=True, exist_ok=True)
    a.route.write_text(json.dumps({"runs": staged, "rejected": rejected}, indent=1))
    print(f"staged {len(staged)} runs, rejected {len(rejected)}")


# --- log parsing -------------------------------------------------------------

RE_VERSION = re.compile(r"^Info: NAMD (\S+) for (\S+)")
RE_DT = re.compile(rf"^Info: TIMESTEP\s+({NUM})")
RE_FIRST = re.compile(r"^Info: FIRST TIMESTEP\s+(\d+)")
RE_PES = re.compile(
    r"Running (?:in|on) .*?(\d+) (?:threads|processes) \(PEs\)|^Info: Running on (\d+) processors"
)
RE_BENCH = re.compile(rf"^Info: Benchmark time: (\d+) CPUs ({NUM}) s/step ({NUM}) (days/ns|ns/day)")
RE_TIMING = re.compile(rf"^TIMING: (\d+)\s+CPU: {NUM}, {NUM}/step\s+Wall: {NUM}, ({NUM})/step")
RE_PERF = re.compile(rf"^PERFORMANCE: (\d+)\s+averaging ({NUM}) ns/day")
RE_WALLCLOCK = re.compile(rf"^WallClock: ({NUM})")
RE_GPU = re.compile(r"binding to (?:CUDA|HIP) device \d+ on \S+: '([^']+)'")
RE_ERROR = re.compile(
    r"^(?:FATAL ERROR|ERROR|Error)[:>]|^\S*\s*ERROR:|^colvars: Error|Stack Traceback|Segmentation fault|CUDA error|cudaErrorMemoryAllocation"
)
RE_WARN = re.compile(r"^Warning[:>]|^WARNING")


def open_text(p: Path):
    return (
        gzip.open(p, "rt", errors="replace") if p.name.lower().endswith(".gz") else p.open(errors="replace")
    )


def ns_per_day(seconds_per_step: float, dt_fs: float) -> float | None:
    if not seconds_per_step or not dt_fs:
        return None
    return dt_fs * 1e-6 * 86400.0 / seconds_per_step


def warn_key(line: str) -> str:
    # Group warnings by their text with numbers and atom types removed.
    text = re.sub(r"^(Warning[:>]|WARNING:?)\s*", "", line).strip()
    text = re.sub(r"\bFOR\b.*$", "FOR ...", text)
    return re.sub(NUM, "N", text)[:120]


def parse_log(path: Path) -> dict:
    piece = {
        "file": path.name,
        "version": None,
        "arch": None,
        "dt_fs": None,
        "first_step": None,
        "pes": None,
        "mode": "CPU",
        "gpus": [],
        "benchmarks": [],
        "timing_s_per_step": [],
        "performance_ns_day": [],
        "wallclock_s": None,
        "exit": None,
        "errors": [],
        "warnings": {},
        "columns": None,
        "rows": [],
        "minimisation_rows": 0,
    }
    cuda = False
    dynamics = True  # ENERGY lines between "Minimizing for" and "Running for" are minimisation
    with open_text(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith("TCL: Minimizing for"):
                dynamics = False
            elif line.startswith("TCL: Running for"):
                dynamics = True
            if line.startswith("ENERGY:") and piece["columns"]:
                if not dynamics:
                    piece["minimisation_rows"] += 1
                    continue
                parts = line.split()[1:]
                try:
                    piece["rows"].append([float(x) for x in parts[: len(piece["columns"])]])
                except ValueError:
                    pass  # a truncated last line from a killed job
                continue
            if line.startswith("ETITLE:"):
                piece["columns"] = piece["columns"] or line.split()[1:]
                continue
            if m := RE_VERSION.match(line):
                piece["version"], piece["arch"] = m.group(1), m.group(2)
                cuda = cuda or "CUDA" in m.group(2) or "HIP" in m.group(2)
            elif m := RE_DT.match(line):
                piece["dt_fs"] = float(m.group(1))
            elif m := RE_FIRST.match(line):
                piece["first_step"] = int(m.group(1))
            elif m := RE_BENCH.match(line):
                sps = float(m.group(2))
                piece["benchmarks"].append({"cpus": int(m.group(1)), "s_per_step": sps})
            elif m := RE_TIMING.match(line):
                piece["timing_s_per_step"].append(float(m.group(2)))
            elif m := RE_PERF.match(line):
                piece["performance_ns_day"].append(float(m.group(2)))
            elif m := RE_WALLCLOCK.match(line):
                piece["wallclock_s"] = float(m.group(1))
            elif line.startswith("Info:") and "GPU-resident" in line:
                piece["mode"] = "GPU-resident"
            elif line.startswith("EXITING:"):
                piece["exit"] = line[len("EXITING:") :].strip()
            elif m := RE_GPU.search(line):
                cuda = True
                if m.group(1) not in piece["gpus"]:
                    piece["gpus"].append(m.group(1))
            elif RE_WARN.match(line):
                key = warn_key(line)
                piece["warnings"][key] = piece["warnings"].get(key, 0) + 1
            elif RE_ERROR.search(line) and "ERROR TOLERANCE" not in line:
                if len(piece["errors"]) < 20:
                    piece["errors"].append(line.strip()[:300])
            if piece["pes"] is None and (m := RE_PES.search(line)):
                piece["pes"] = int(m.group(1) or m.group(2))
    if piece["exit"] and "benchmark time" in piece["exit"]:
        # benchmarkTime ends the run through an abort that prints a stack trace.
        piece["errors"] = [e for e in piece["errors"] if "Stack Traceback" not in e]
    if piece["mode"] == "CPU" and cuda:
        piece["mode"] = "GPU-offload"
    return piece


def join_pieces(pieces: list[dict]) -> tuple[list[str], list[list[float]], list[str]]:
    """One table over all pieces on a continuous simulated time axis in ns.

    Pieces are read in file-name order and joined on their column names (NaN where
    a piece lacks a column, e.g. TOTAL3 vs TOTALAVG). A piece that starts above
    step 0, at or before the last step so far, continues from a restart file: the
    earlier rows from that step on are replaced. A piece that starts at step 0
    begins a new step count and goes after the previous piece; its first line
    repeats the restart state and is dropped.
    """
    columns: list[str] = []
    for p in pieces:
        columns += [c for c in p["columns"] or [] if c not in columns]
    notes = [f"{p['file']}: no ENERGY lines from dynamics, not on the time axis" for p in pieces if not p["rows"]]
    if "TS" not in columns:
        return [], [], notes
    kept: list[tuple[int, int, bool, dict]] = []  # piece index, step count, first row of its piece, row
    count = 0
    for i, p in enumerate(pieces):
        if not p["rows"]:
            continue
        body = [dict(zip(p["columns"], r)) for r in p["rows"]]
        first = body[0]["TS"]
        if kept and 0 < first <= kept[-1][3]["TS"]:
            overlap = first < kept[-1][3]["TS"]  # equal is a plain continuation
            n = len(kept)
            while kept and kept[-1][1] == count and kept[-1][3]["TS"] >= first:
                kept.pop()
            if overlap:
                notes.append(f"{p['file']}: restarts at step {first:.0f}, replacing {n - len(kept)} earlier energy lines")
        elif kept and first == 0:
            count += 1
            body = body[1:]
        kept += [(i, count, k == 0, row) for k, row in enumerate(body)]
    rows, prev = [], None  # prev: (time_ns, step, dt_fs, step count)
    for i, cnt, starts_piece, row in kept:
        dt = pieces[i]["dt_fs"] or 1.0
        ts = row["TS"]
        if prev is None:
            t = 0.0
        elif cnt != prev[3]:
            # New step count: time runs on from the dropped restart line at step 0.
            first = pieces[i]["rows"][0][pieces[i]["columns"].index("TS")]
            t = prev[0] + (ts - first) * dt * 1e-6
        else:
            # The step into a piece's first line was simulated by the piece before.
            t = prev[0] + (ts - prev[1]) * (prev[2] if starts_piece else dt) * 1e-6
        prev = (t, ts, dt, cnt)
        rows.append([t, float(i), *(row.get(c, float("nan")) for c in columns)])
    return ["time_ns", "piece", *columns], rows, notes


def window_stats(t, y, window: float) -> dict:
    """Descriptive numbers over the last `window` fraction of the simulated time."""
    import numpy as np

    t, y = np.asarray(t), np.asarray(y)
    ok = np.isfinite(y)
    t, y = t[ok], y[ok]
    if len(y) < 4:
        return {}
    keep = t >= t[-1] - window * (t[-1] - t[0])
    tw, yw = t[keep], y[keep]
    if len(yw) < 4:
        return {}
    half = len(yw) // 2
    first, second = yw[:half], yw[half:]
    std = float(np.std(yw, ddof=1))
    slope = float(np.polyfit(tw, yw, 1)[0]) if np.ptp(tw) > 0 else float("nan")
    shift = float(np.mean(second) - np.mean(first))
    return {
        "samples": int(len(yw)),
        "from_ns": float(tw[0]),
        "to_ns": float(tw[-1]),
        "mean": float(np.mean(yw)),
        "std": std,
        "drift_per_ns": slope,
        "half_shift": shift,
        "half_shift_in_std": shift / std if std > 0 else float("nan"),
    }


def plot_traces(header, rows, pieces, out: Path, title: str) -> bool:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    data = np.asarray(rows)
    t = data[:, 0]
    panels = [c for c in ("TEMP", "PRESSURE", "VOLUME", "POTENTIAL") if c in header]
    if not panels:
        return False
    units = {"TEMP": "K", "PRESSURE": "bar", "VOLUME": "Å³", "POTENTIAL": "kcal/mol"}
    fig, axes = plt.subplots(len(panels), 1, figsize=(9, 2.2 * len(panels)), sharex=True)
    axes = np.atleast_1d(axes)
    starts = [t[np.argmax(data[:, 1] == i)] for i in range(1, len(pieces)) if (data[:, 1] == i).any()]
    for ax, col in zip(axes, panels):
        ax.plot(t, data[:, header.index(col)], lw=0.8, color="#3b5bdb")
        avg = {"PRESSURE": "PRESSAVG"}.get(col)
        if avg in header:
            ax.plot(t, data[:, header.index(avg)], lw=0.8, color="#e8590c", label="PRESSAVG")
            ax.legend(loc="upper right", fontsize=7, frameon=False)
        for s in starts:
            ax.axvline(s, color="0.75", lw=0.6, ls="--")
        ax.set_ylabel(f"{col}\n({units[col]})", fontsize=8)
        ax.tick_params(labelsize=7)
    axes[-1].set_xlabel("simulated time (ns), dashed lines: next log file", fontsize=8)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    plt.close(fig)
    return True


# --- trajectory --------------------------------------------------------------


def analyse_trajectory(run: Path, selection: str, out: Path) -> dict:
    import warnings

    import MDAnalysis as mda
    import numpy as np
    from MDAnalysis.analysis.align import rotation_matrix

    warnings.filterwarnings("ignore")
    files = sorted(run.iterdir(), key=natural_key)
    dcds = [p for p in files if p.suffix.lower() == ".dcd"]
    psf = [p for p in files if p.suffix.lower() == ".psf"]
    pdb = [p for p in files if p.suffix.lower() == ".pdb"]
    topology = (psf or pdb)[0]
    u = mda.Universe(str(topology), [str(p) for p in dcds])
    sel = u.select_atoms(selection)
    if sel.n_atoms < 3:
        raise ValueError(f"selection '{selection}' matched {sel.n_atoms} atoms in {topology.name}")
    if u.trajectory.ts.dimensions is not None:
        # wrapAll moves each molecule back into the cell on its own; undo those jumps so a
        # multi-chain selection stays together. A selection already split in the first
        # frame is not repaired.
        from MDAnalysis.transformations import NoJump

        u.trajectory.add_transformations(NoJump())
    masses = None  # plain geometric fit, the same for PSF and PDB topologies
    u.trajectory[0]
    ref = sel.positions - sel.positions.mean(axis=0)
    times, rmsd, rg = [], [], []
    total = np.zeros_like(ref, dtype=np.float64)
    total_sq = np.zeros(len(ref), dtype=np.float64)
    offset = 0.0
    for ts in u.trajectory:
        # Each DCD counts its own time; a segment that starts again at 0 follows the last frame.
        if times and (ts.time + offset) / 1000.0 <= times[-1]:
            offset = times[-1] * 1000.0 + ts.dt - ts.time
        x = sel.positions - sel.positions.mean(axis=0)
        r, value = rotation_matrix(x, ref, weights=masses)
        fitted = x @ r.T
        total += fitted
        total_sq += (fitted**2).sum(axis=1)
        times.append((ts.time + offset) / 1000.0)
        rmsd.append(float(value))
        rg.append(float(sel.radius_of_gyration()))
    n = len(times)
    mean = total / n
    # RMSF after fitting every frame to the first one.
    rmsf = np.sqrt(np.maximum(total_sq / n - (mean**2).sum(axis=1), 0.0))
    with (out / "trajectory.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "time_ns", "rmsd_A", "rg_A"])
        for i, (t, a, b) in enumerate(zip(times, rmsd, rg)):
            w.writerow([i, f"{t:.4f}", f"{a:.4f}", f"{b:.4f}"])
    with (out / "rmsf.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["segid", "resid", "resname", "name", "rmsf_A"])
        for atom, v in zip(sel, rmsf):
            w.writerow([atom.segid, atom.resid, atom.resname, atom.name, f"{v:.4f}"])

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(11, 2.8))
    axes[0].plot(times, rmsd, lw=0.9, color="#3b5bdb")
    axes[0].set(xlabel="time (ns)", ylabel="RMSD (Å)")
    axes[1].plot(times, rg, lw=0.9, color="#2f9e44")
    axes[1].set(xlabel="time (ns)", ylabel="Rg (Å)")
    axes[2].plot(np.arange(len(rmsf)), rmsf, lw=0.8, color="#e8590c")
    axes[2].set(xlabel="selected atom index", ylabel="RMSF (Å)")
    for ax in axes:
        ax.tick_params(labelsize=7)
        ax.xaxis.label.set_size(8)
        ax.yaxis.label.set_size(8)
    fig.suptitle(f"{selection} ({sel.n_atoms} atoms, {n} frames)", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "trajectory.png", dpi=110)
    plt.close(fig)
    return {
        "topology": topology.name,
        "dcd_files": len(dcds),
        "frames": n,
        "selection": selection,
        "atoms": int(sel.n_atoms),
        "first_ns": times[0],
        "last_ns": times[-1],
        "rmsd_mean_A": float(np.mean(rmsd)),
        "rmsd_last_A": rmsd[-1],
        "rmsd_max_A": float(np.max(rmsd)),
        "rg_mean_A": float(np.mean(rg)),
        "rg_std_A": float(np.std(rg, ddof=1)) if n > 1 else 0.0,
        "rmsf_max_A": float(np.max(rmsf)),
    }


# --- analyse -----------------------------------------------------------------


def analyse(a: argparse.Namespace) -> None:
    import numpy as np

    run, out = a.run, a.out
    out.mkdir(parents=True, exist_ok=True)
    name = run.name
    result: dict = {"run": name, "status": "ok", "notes": []}
    logs = sorted((p for p in run.iterdir() if is_log(p)), key=natural_key)
    pieces = []
    for p in logs:
        try:
            pieces.append(parse_log(p))
        except Exception as exc:  # an unreadable piece is listed, not fatal
            result["notes"].append(f"{p.name}: unreadable ({exc})")
    usable = [p for p in pieces if p["rows"] or p["benchmarks"] or p["timing_s_per_step"]]
    result["log_files"] = len(logs)
    if pieces:
        versions = sorted({p["version"] for p in pieces if p["version"]})
        modes = sorted({p["mode"] for p in pieces})
        gpus = sorted({g for p in pieces for g in p["gpus"]})
        last = pieces[-1]
        result.update(
            {
                "namd_version": ", ".join(versions),
                "build": ", ".join(sorted({p["arch"] for p in pieces if p["arch"]})),
                "mode": ", ".join(modes),
                "gpus": ", ".join(gpus),
                "pes": max((p["pes"] or 0) for p in pieces) or None,
                "timestep_fs": ", ".join(sorted({f"{p['dt_fs']:g}" for p in pieces if p["dt_fs"]})),
                "finished": last["wallclock_s"] is not None and not last["errors"],
                "wallclock_h": round(sum(p["wallclock_s"] or 0 for p in pieces) / 3600, 3),
                "errors": [f"{p['file']}: {e}" for p in pieces for e in p["errors"]][:20],
                "exits": [f"{p['file']}: {p['exit']}" for p in pieces if p["exit"]],
            }
        )
        warnings: dict[str, int] = {}
        for p in pieces:
            for k, v in p["warnings"].items():
                warnings[k] = warnings.get(k, 0) + v
        result["warnings"] = dict(sorted(warnings.items(), key=lambda kv: -kv[1])[:15])
        result["warning_count"] = sum(warnings.values())

        # Speed: Benchmark lines (after the first load balancing), TIMING wall
        # time per step and NAMD 3 PERFORMANCE averages, as ns/day.
        speed = []
        for p in pieces:
            bench = [ns_per_day(b["s_per_step"], p["dt_fs"]) for b in p["benchmarks"]]
            timing = [ns_per_day(s, p["dt_fs"]) for s in p["timing_s_per_step"]]
            speed.append(
                {
                    "file": p["file"],
                    "pes": p["pes"],
                    "mode": p["mode"],
                    "benchmark_ns_day": round(bench[-1], 3) if bench and bench[-1] else None,
                    "timing_ns_day_median": round(float(np.median([x for x in timing if x])), 3)
                    if any(timing)
                    else None,
                    "performance_ns_day_last": p["performance_ns_day"][-1]
                    if p["performance_ns_day"]
                    else None,
                }
            )
        result["speed"] = speed
        bench_all = [s["benchmark_ns_day"] for s in speed if s["benchmark_ns_day"]]
        timing_all = [s["timing_ns_day_median"] for s in speed if s["timing_ns_day_median"]]
        result["benchmark_ns_day_median"] = round(float(np.median(bench_all)), 3) if bench_all else None
        result["timing_ns_day_median"] = round(float(np.median(timing_all)), 3) if timing_all else None

        header, rows, join_notes = join_pieces(pieces)
        result["notes"] += join_notes
        dropped_min = sum(p["minimisation_rows"] for p in pieces)
        if dropped_min:
            result["notes"].append(f"{dropped_min} minimisation energy lines left out of the traces")
        if rows:
            with (out / "energies.csv").open("w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(header)
                w.writerows(rows)
            data = np.asarray(rows)
            result["energy_samples"] = len(rows)
            result["simulated_ns"] = round(float(data[-1, 0]), 4)
            result["equilibration"] = {
                col: window_stats(data[:, 0], data[:, header.index(col)], a.window)
                for col in TRACES
                if col in header
            }
            result["window_fraction"] = a.window
            plot_traces(header, rows, pieces, out / "traces.png", f"{name}: {len(pieces)} log files")
        elif not usable:
            result["notes"].append("no ENERGY lines in the log files")

    has_traj = any(p.suffix.lower() == ".dcd" for p in run.iterdir()) and any(
        p.suffix.lower() in TOPOLOGY_SUFFIXES for p in run.iterdir()
    )
    if has_traj:
        try:
            result["trajectory"] = analyse_trajectory(run, a.selection, out)
        except Exception as exc:  # keep the log results; report why the DCD failed
            result["notes"].append(f"trajectory: {exc}")
    if not usable and "trajectory" not in result:
        result["status"] = "failed: no ENERGY, Benchmark or TIMING lines and no readable trajectory"
    (out / "result.json").write_text(json.dumps(result, indent=1, default=str))
    print(json.dumps({k: v for k, v in result.items() if k not in ("speed", "warnings")}, default=str))


# --- summary -----------------------------------------------------------------

COLUMNS = [
    "run",
    "status",
    "namd_version",
    "build",
    "mode",
    "gpus",
    "pes",
    "timestep_fs",
    "log_files",
    "finished",
    "simulated_ns",
    "wallclock_h",
    "benchmark_ns_day_median",
    "timing_ns_day_median",
    "TEMP_mean",
    "TEMP_std",
    "TEMP_drift_per_ns",
    "PRESSURE_mean",
    "PRESSURE_std",
    "VOLUME_mean",
    "VOLUME_drift_per_ns",
    "VOLUME_half_shift_in_std",
    "POTENTIAL_drift_per_ns",
    "POTENTIAL_half_shift_in_std",
    "window",
    "rmsd_mean_A",
    "rmsd_last_A",
    "rg_mean_A",
    "rmsf_max_A",
    "frames",
    "warning_count",
    "errors",
    "notes",
]


def flatten(r: dict) -> dict:
    row = {k: r.get(k, "") for k in COLUMNS}
    for col, s in (r.get("equilibration") or {}).items():
        for key in ("mean", "std", "drift_per_ns", "half_shift_in_std"):
            if f"{col}_{key}" in COLUMNS and s:
                row[f"{col}_{key}"] = s.get(key)
        if s and not row.get("window"):
            row["window"] = f"{s['from_ns']:.3f}-{s['to_ns']:.3f} ns"
    tr = r.get("trajectory") or {}
    for key, col in (
        ("rmsd_mean_A", "rmsd_mean_A"),
        ("rmsd_last_A", "rmsd_last_A"),
        ("rg_mean_A", "rg_mean_A"),
        ("rmsf_max_A", "rmsf_max_A"),
        ("frames", "frames"),
    ):
        row[col] = tr.get(key, "")
    row["errors"] = " | ".join(r.get("errors") or [])
    row["notes"] = " | ".join((r.get("exits") or []) + (r.get("notes") or []))
    return row


def fmt(v):
    if isinstance(v, float):
        return f"{v:.6g}" if abs(v) >= 1e-3 or v == 0 else f"{v:.3e}"
    return v


def embed(png: Path) -> str:
    if not png.exists():
        return ""
    data = base64.b64encode(png.read_bytes()).decode()
    return f"<img src='data:image/png;base64,{data}' style='max-width:100%'>"


def summary(a: argparse.Namespace) -> None:
    info = json.loads(a.route.read_text())
    results = []
    for name in info["runs"]:
        res = a.results / name / "result.json"
        if res.exists():
            results.append(json.loads(res.read_text()))
        else:
            # analyse writes a result for every error it can catch; only a killed task leaves none.
            results.append({"run": name, "status": "dropped: the analysis stopped before writing a result (out of memory or time)"})
    for bad in info["rejected"]:
        results.append({"run": bad["run"], "status": f"rejected: {bad['reason']}"})
    rows = [flatten(r) for r in results]
    a.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with a.out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(r.get(k, "")) for k in COLUMNS})

    ok = [r for r in results if r["status"] == "ok"]
    other = [r for r in results if r["status"] != "ok"]
    short = [
        "run",
        "status",
        "namd_version",
        "mode",
        "simulated_ns",
        "finished",
        "benchmark_ns_day_median",
        "timing_ns_day_median",
        "TEMP_mean",
        "PRESSURE_mean",
        "VOLUME_drift_per_ns",
        "rmsd_mean_A",
        "warning_count",
    ]
    head = "".join(f"<th>{c}</th>" for c in short)
    body = "".join(
        "<tr>" + "".join(f"<td>{html.escape(str(fmt(r.get(c, ''))))}</td>" for c in short) + "</tr>"
        for r in rows
    )
    sections = []
    for r in ok:
        d = a.results / r["run"]
        eq = r.get("equilibration") or {}
        eq_rows = "".join(
            f"<tr><td>{c}</td>"
            + "".join(
                f"<td>{fmt(s.get(k, ''))}</td>"
                for k in (
                    "from_ns",
                    "to_ns",
                    "samples",
                    "mean",
                    "std",
                    "drift_per_ns",
                    "half_shift",
                    "half_shift_in_std",
                )
            )
            + "</tr>"
            for c, s in eq.items()
            if s
        )
        speed_rows = "".join(
            "<tr>"
            + "".join(
                f"<td>{html.escape(str(fmt(s.get(k)) if s.get(k) is not None else ''))}</td>"
                for k in (
                    "file",
                    "mode",
                    "pes",
                    "benchmark_ns_day",
                    "timing_ns_day_median",
                    "performance_ns_day_last",
                )
            )
            + "</tr>"
            for s in r.get("speed") or []
        )
        warn_rows = "".join(
            f"<tr><td>{n}</td><td>{html.escape(k)}</td></tr>" for k, n in (r.get("warnings") or {}).items()
        )
        errs = "".join(f"<li><code>{html.escape(e)}</code></li>" for e in r.get("errors") or [])
        notes = "".join(f"<li>{html.escape(n)}</li>" for n in (r.get("exits") or []) + (r.get("notes") or []))
        sections.append(
            f"<h2>{html.escape(r['run'])}</h2>"
            f"<p>NAMD {html.escape(str(r.get('namd_version', '')))} · {html.escape(str(r.get('mode', '')))}"
            f" · {r.get('log_files', 0)} log files · {fmt(r.get('simulated_ns', ''))} ns"
            f" · finished cleanly: {r.get('finished', '')}</p>"
            + embed(d / "traces.png")
            + (
                "<h3>Equilibration numbers (last part of the run)</h3><p>Descriptive only: mean, standard "
                "deviation, linear drift per ns, and the shift between the two halves of the window.</p>"
                "<table><tr><th>quantity</th><th>from ns</th><th>to ns</th><th>samples</th><th>mean</th>"
                "<th>std</th><th>drift per ns</th><th>half shift</th><th>half shift / std</th></tr>"
                f"{eq_rows}</table>"
                if eq_rows
                else ""
            )
            + (
                "<h3>Speed per log file (ns/day)</h3><table><tr><th>file</th><th>mode</th><th>PEs</th>"
                "<th>Benchmark</th><th>TIMING median</th><th>PERFORMANCE</th></tr>"
                f"{speed_rows}</table>"
                if speed_rows
                else ""
            )
            + (embed(d / "trajectory.png") if (d / "trajectory.png").exists() else "")
            + (f"<h3>Errors</h3><ul>{errs}</ul>" if errs else "")
            + (
                "<h3>Warnings (grouped)</h3><table><tr><th>count</th><th>warning</th></tr>"
                f"{warn_rows}</table>"
                if warn_rows
                else ""
            )
            + (f"<h3>Notes</h3><ul>{notes}</ul>" if notes else "")
        )
    listed = "".join(f"<li>{html.escape(r['run'])}: {html.escape(r['status'])}</li>" for r in other)
    a.out_html.write_text(
        "<!doctype html><meta charset='utf-8'><title>NAMD Run Report</title>"
        "<style>body{font-family:sans-serif;margin:2em;max-width:1100px}table{border-collapse:collapse;margin:.5em 0}"
        "td,th{border:1px solid #ccc;padding:3px 7px;font-size:12px}code{font-size:11px}</style>"
        f"<h1>NAMD Run Report</h1><p>{len(ok)} of {len(results)} runs analysed.</p>"
        + (f"<p>Not analysed:</p><ul>{listed}</ul>" if listed else "")
        + f"<table><tr>{head}</tr>{body}</table>"
        + "".join(sections)
    )
    print(f"{len(ok)} ok, {len(other)} not analysed: {[r['run'] for r in other]}")


def main() -> None:
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("route")
    r.add_argument("--runs", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--route", type=Path, required=True)
    d = sub.add_parser("analyse")
    d.add_argument("--run", type=Path, required=True)
    d.add_argument("--selection", default="protein and name CA")
    d.add_argument("--window", type=float, default=0.5)
    d.add_argument("--out", type=Path, required=True)
    s = sub.add_parser("summary")
    s.add_argument("--results", type=Path, required=True)
    s.add_argument("--route", type=Path, required=True)
    s.add_argument("--out-csv", type=Path, required=True)
    s.add_argument("--out-html", type=Path, required=True)
    a = p.parse_args()
    if a.cmd == "analyse" and not 0.05 <= a.window <= 1.0:
        raise SystemExit("--window must be between 0.05 and 1")
    try:
        {"route": route, "analyse": analyse, "summary": summary}[a.cmd](a)
    except SystemExit:
        raise
    except Exception as exc:
        traceback.print_exc()
        if a.cmd != "analyse":
            raise SystemExit(1)
        # One bad run must not hide its reason: the summary lists it as failed with this text.
        a.out.mkdir(parents=True, exist_ok=True)
        status = f"failed: {type(exc).__name__}: {exc}"[:300]
        (a.out / "result.json").write_text(json.dumps({"run": a.run.name, "status": status}))


if __name__ == "__main__":
    main()

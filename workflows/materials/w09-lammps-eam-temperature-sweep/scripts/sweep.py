"""LAMMPS EAM temperature sweep: setup and one temperature point.

setup  (stdlib) fetch the EAM setfl file, read the element's lattice from its
       header and write one point file per temperature.
run    (in the conda env with LAMMPS) run the heating branch (from the perfect
       crystal) and the cooling branch (from a melt) at one temperature with
       mpiexec, then reduce the time series to means, a diffusion coefficient
       and an averaged g(r).
"""

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

# Diffusion coefficient above this counts as liquid (A^2/ps): 0.01 A^2/ps =
# 1e-6 cm^2/s. Liquid metals near melting sit around 1e-5 cm^2/s or more; a
# crystal's or a quenched glass's MSD stays nearly flat.
LIQUID_D = 0.01


def read_setfl(path: Path, element: str) -> dict:
    """Return mass, lattice constant and lattice type of one setfl element."""
    lines = path.read_text().splitlines()
    head = lines[3].split()
    n_el, names = int(head[0]), head[1 : 1 + int(head[0])]
    if element not in names:
        sys.exit(f"element {element!r} not in this file; it has {names}")
    nrho, _, nr, _, cutoff = lines[4].split()[:5]
    # Each element block: one header line, then F(rho) and rho(r) tables.
    nums_per_el = int(nrho) + int(nr)
    idx, line = names.index(element), 5
    for _ in range(idx):
        line += 1
        count = 0
        while count < nums_per_el:
            count += len(lines[line].split())
            line += 1
    z, mass, a0, lat = lines[line].split()[:4]
    lat = lat.lower()
    if lat not in ("fcc", "bcc"):
        sys.exit(f"{element} lattice in the file is {lat!r}; this flow builds fcc or bcc only")
    return {
        "element": element,
        "elements": names,
        "n_elements": n_el,
        "z": int(float(z)),
        "mass": float(mass),
        "a0": float(a0),
        "lattice": lat,
        "cutoff": float(cutoff),
    }


def setup(a: argparse.Namespace) -> None:
    pot = Path(a.out_potential)
    pot.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(a.url, headers={"User-Agent": "horus-workflow"})
    with urllib.request.urlopen(req, timeout=120) as r:
        pot.write_bytes(r.read())
    info = read_setfl(pot, a.element.strip())
    temps = sorted({float(t) for t in re.split(r"[\s,;]+", a.temperatures.strip()) if t})
    if not temps or len(temps) > 24 or min(temps) <= 0:
        sys.exit("give 1-24 positive temperatures")
    if a.steps_prod % 100 or a.steps_eq % 100 or a.steps_prod < 1000:
        sys.exit("steps must be multiples of 100, production at least 1000")
    if a.melt_k <= max(temps):
        sys.exit(f"melt temperature {a.melt_k} K must be above the highest sweep temperature")
    out = Path(a.out_points)
    out.mkdir(parents=True, exist_ok=True)
    for t in temps:
        point = {
            **info,
            "url": a.url,
            "T": t,
            "cells": int(a.cells),
            "melt_K": float(a.melt_k),
            "pressure_bar": float(a.pressure),
            "steps_eq": int(a.steps_eq),
            "steps_prod": int(a.steps_prod),
        }
        (out / f"T{t:07.1f}.json").write_text(json.dumps(point, indent=1))
    Path(a.out_setup).write_text(json.dumps({**info, "url": a.url, "temperatures": temps}, indent=1))


INPUT = """# {branch} branch at {T} K, written by sweep.py
units           metal
atom_style      atomic
boundary        p p p
lattice         {lattice} {a0}
region          box block 0 {cells} 0 {cells} 0 {cells}
create_box      1 box
create_atoms    1 box
pair_style      eam/alloy
pair_coeff      * * {potential} {element}
neighbor        2.0 bin
neigh_modify    delay 0 every 1 check yes
timestep        0.001
thermo          1000
thermo_style    custom step temp pe etotal press vol density
thermo_modify   flush yes

velocity        all create {T_start} {seed} mom yes rot yes dist gaussian loop geom
{melt}
fix             md all npt temp {T} {T} $(100.0*dt) iso {P} {P} $(1000.0*dt)
run             {steps_eq}

reset_timestep  0
variable        peat equal pe/atoms
variable        etat equal etotal/atoms
variable        vat equal vol/atoms
variable        rho equal density
compute         msd all msd com yes
compute         gr all rdf 100
fix             series all ave/time 100 1 100 c_thermo_temp c_thermo_press v_peat v_etat v_vat v_rho c_msd[4] file series.dat
fix             rdf all ave/time 100 {rdf_repeat} {steps_prod} c_gr[*] file rdf.dat mode vector
run             {steps_prod}
write_data      final.data
"""

COEX = """# coexistence at {T} K, written by sweep.py
units           metal
atom_style      atomic
boundary        p p p
lattice         {lattice} {a0}
region          box block 0 {cells} 0 {cells} 0 {cells2}
create_box      1 box
create_atoms    1 box
pair_style      eam/alloy
pair_coeff      * * {potential} {element}
neighbor        2.0 bin
neigh_modify    delay 0 every 1 check yes
timestep        0.001
thermo          1000
thermo_style    custom step temp pe etotal press vol density
thermo_modify   flush yes

# melt the top half at fixed volume while the bottom half stays a frozen crystal
region          top block INF INF INF INF {cells} INF
group           liquid region top
group           solid subtract all liquid
velocity        liquid create {melt_K} {seed} mom yes rot yes dist gaussian loop geom
fix             hold solid setforce 0.0 0.0 0.0
fix             melt liquid nvt temp {melt_K} {melt_K} $(100.0*dt)
run             {steps_half}
unfix           melt
unfix           hold

# both halves at T: the interface moves towards the stable phase
velocity        all create {T} {seed2} mom yes rot yes dist gaussian loop geom
fix             md all npt temp {T} {T} $(100.0*dt) x {P} {P} $(1000.0*dt) y {P} {P} $(1000.0*dt) z {P} {P} $(1000.0*dt) couple xy
variable        peat equal pe/atoms
fix             series all ave/time 100 1 100 c_thermo_temp v_peat file series.dat
run             {steps_coex}
write_data      final.data
"""

MELT = """fix             md all npt temp {melt_K} {melt_K} $(100.0*dt) iso {P} {P} $(1000.0*dt)
run             {steps_melt}
unfix           md"""


def read_series(path: Path) -> list[list[float]]:
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        rows.append([float(x) for x in line.split()])
    return rows


def read_rdf(path: Path) -> list[tuple[float, float]]:
    """Last (production-averaged) block of a fix ave/time vector file."""
    lines = [l for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]
    nrows = int(lines[-1].split()[0])
    block = lines[-nrows:]
    return [(float(p[1]), float(p[2])) for p in (l.split() for l in block)]


def stats(xs: list[float]) -> tuple[float, float]:
    n = len(xs)
    m = sum(xs) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / max(n - 1, 1))
    return m, sd


def slope(ts: list[float], ys: list[float]) -> float:
    mt, my = sum(ts) / len(ts), sum(ys) / len(ys)
    den = sum((t - mt) ** 2 for t in ts)
    return sum((t - mt) * (y - my) for t, y in zip(ts, ys)) / den if den else 0.0


def run_branch(point: dict, branch: str, potential: Path, workdir: Path, np_: int) -> dict:
    workdir.mkdir(parents=True, exist_ok=True)
    shutil.copy(potential, workdir / "potential.eam.alloy")
    T = point["T"]
    melt = ""
    if branch == "cooling":
        melt = MELT.format(melt_K=point["melt_K"], P=point["pressure_bar"], steps_melt=point["steps_eq"])
    seed = 12345 + int(T)
    text = INPUT.format(
        branch=branch,
        T=T,
        lattice=point["lattice"],
        a0=point["a0"],
        cells=point["cells"],
        potential="potential.eam.alloy",
        element=point["element"],
        T_start=point["melt_K"] if branch == "cooling" else T,
        seed=seed,
        melt=melt,
        P=point["pressure_bar"],
        steps_eq=point["steps_eq"],
        steps_prod=point["steps_prod"],
        rdf_repeat=point["steps_prod"] // 100,
    )
    (workdir / "in.lammps").write_text(text)
    env = {**os.environ, "OMP_NUM_THREADS": "1"}
    cmd = ["mpiexec", "-n", str(np_), "lmp", "-in", "in.lammps", "-log", "log.lammps", "-screen", "none"]
    proc = subprocess.run(cmd, cwd=workdir, env=env)
    log = (workdir / "log.lammps").read_text(errors="replace") if (workdir / "log.lammps").exists() else ""
    if proc.returncode != 0:
        tail = "\n".join(log.splitlines()[-30:])
        sys.exit(f"LAMMPS failed in the {branch} branch at {T} K (exit {proc.returncode}):\n{tail}")
    version = re.search(r"^LAMMPS \((.+?)\)", log, re.M)
    rows = read_series(workdir / "series.dat")
    cols = list(zip(*rows))
    step, temp, press, pe, et, vat, rho, msd = cols
    t_ps = [s * 0.001 for s in step]
    half = len(t_ps) // 2
    d_slope = slope(t_ps[half:], msd[half:])  # A^2/ps, MSD = 6 D t
    D = d_slope / 6.0
    rdf = read_rdf(workdir / "rdf.dat")
    peak = max(rdf, key=lambda p: p[1])
    out = {
        "branch": branch,
        "T_target": T,
        "T_mean": stats(list(temp))[0],
        "press_bar": stats(list(press))[0],
        "pe_eV_atom": stats(list(pe))[0],
        "pe_sd": stats(list(pe))[1],
        "etotal_eV_atom": stats(list(et))[0],
        "vol_A3_atom": stats(list(vat))[0],
        "density_g_cm3": stats(list(rho))[0],
        "density_sd": stats(list(rho))[1],
        "D_A2_ps": D,
        "D_cm2_s": D * 1e-4,
        "phase": "liquid" if D > LIQUID_D else "solid",
        "gr_peak_r": peak[0],
        "gr_peak": peak[1],
        "msd_final_A2": msd[-1],
        "lammps_version": version.group(1) if version else None,
    }
    (workdir / "result.json").write_text(json.dumps(out, indent=1))
    with open(workdir / "rdf.csv", "w") as f:
        f.write("r_A,g\n")
        f.writelines(f"{r},{g}\n" for r, g in rdf)
    return out


def run_coex(point: dict, potential: Path, workdir: Path, np_: int, refs: dict) -> dict:
    """Half crystal, half melt at T: does the solid grow or melt?"""
    workdir.mkdir(parents=True, exist_ok=True)
    shutil.copy(potential, workdir / "potential.eam.alloy")
    T = point["T"]
    text = COEX.format(
        T=T, lattice=point["lattice"], a0=point["a0"], cells=point["cells"],
        cells2=2 * point["cells"], potential="potential.eam.alloy", element=point["element"],
        melt_K=point["melt_K"], seed=24680 + int(T), seed2=13579 + int(T), P=point["pressure_bar"],
        steps_half=point["steps_eq"] // 2, steps_coex=point["steps_eq"] + point["steps_prod"],
    )
    (workdir / "in.lammps").write_text(text)
    env = {**os.environ, "OMP_NUM_THREADS": "1"}
    cmd = ["mpiexec", "-n", str(np_), "lmp", "-in", "in.lammps", "-log", "log.lammps", "-screen", "none"]
    proc = subprocess.run(cmd, cwd=workdir, env=env)
    if proc.returncode != 0:
        log = (workdir / "log.lammps").read_text(errors="replace") if (workdir / "log.lammps").exists() else ""
        sys.exit(f"LAMMPS failed in the coexistence run at {T} K:\n" + "\n".join(log.splitlines()[-30:]))
    rows = read_series(workdir / "series.dat")
    pe = [r[2] for r in rows]
    n = len(pe)
    # skip the first 10% (thermostat transient), compare the next 20% with the last 20%
    start = stats(pe[n // 10 : n // 10 + n // 5])[0]
    end = stats(pe[-(n // 5) :])[0]
    # latent heat per atom from the two pure branches when both are usable
    sol, liq = refs["heating"], refs["cooling"]
    latent = (liq["pe_eV_atom"] - sol["pe_eV_atom"]) if sol["phase"] == "solid" and liq["phase"] == "liquid" else None
    scale = latent if latent and latent > 0 else 0.1
    delta = end - start
    if delta < -0.05 * scale:
        verdict = "solid grows"
    elif delta > 0.05 * scale:
        verdict = "melts"
    else:
        verdict = "unchanged"
    frac = None
    if latent and latent > 0:
        frac = max(0.0, min(1.0, (liq["pe_eV_atom"] - end) / latent))
    out = {"T_target": T, "pe_start": start, "pe_end": end, "delta_pe": delta,
           "latent_eV_atom": latent, "solid_fraction_end": frac, "verdict": verdict}
    (workdir / "result.json").write_text(json.dumps(out, indent=1))
    return out


def run(a: argparse.Namespace) -> None:
    point = json.loads(Path(a.point).read_text())
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res = {b: run_branch(point, b, Path(a.potential), out / b, a.np) for b in ("heating", "cooling")}
    res["coexistence"] = run_coex(point, Path(a.potential), out / "coexistence", a.np, res)
    (out / "point.json").write_text(json.dumps({"point": point, **res}, indent=1))


def main() -> None:
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("setup")
    s.add_argument("--url", required=True)
    s.add_argument("--element", required=True)
    s.add_argument("--temperatures", required=True)
    s.add_argument("--cells", type=int, required=True)
    s.add_argument("--melt-k", type=float, required=True)
    s.add_argument("--pressure", type=float, required=True)
    s.add_argument("--steps-eq", type=int, required=True)
    s.add_argument("--steps-prod", type=int, required=True)
    s.add_argument("--out-potential", required=True)
    s.add_argument("--out-points", required=True)
    s.add_argument("--out-setup", required=True)
    r = sub.add_parser("run")
    r.add_argument("--point", required=True)
    r.add_argument("--potential", required=True)
    r.add_argument("--np", type=int, default=4)
    r.add_argument("--out", required=True)
    a = p.parse_args()
    setup(a) if a.cmd == "setup" else run(a)


if __name__ == "__main__":
    main()

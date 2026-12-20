"""Quantum ESPRESSO equation of state: setup, one volume point, fit.

setup   read every structure, fetch the SSSP pseudopotentials it needs from the
        Materials Cloud Archive, and write one point file per volume (the
        input cell scaled isotropically, same k-mesh at every volume).
run     write the pw.x input of one volume, run it with mpiexec and keep the
        energy, pressure and timing.
report  per structure, fit the third-order Birch-Murnaghan equation of state
        (a cubic polynomial in V^(-2/3)) and write V0, E0, B0, B0', the
        lattice parameters at V0, the CSV, JSON, plot and HTML report.
"""

import argparse
import base64
import csv
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

RY_EV = 13.605693122994
RY_BOHR_EV_A = RY_EV / 0.529177210903
EV_A3_GPA = 160.21766208
SSSP_MIRRORS = (
    "https://archive.materialscloud.org/api/records/rcyfm-68h65/files",
    "https://materialscloud-archive-failover.cineca.it/api/records/rcyfm-68h65/files",
)
SSSP_VERSION = "1.3.0"


def numbers(text: str) -> list[float]:
    return [float(t) for t in re.split(r"[\s,;]+", text.strip()) if t]


def fetch(path: str) -> bytes:
    """Download a file of the SSSP record, trying the archive and then its failover copy."""
    errors = []
    for attempt in range(3):
        for base in SSSP_MIRRORS:
            req = urllib.request.Request(f"{base}/{path}/content", headers={"User-Agent": "horus-workflow"})
            try:
                with urllib.request.urlopen(req, timeout=300) as r:
                    return r.read()
            except OSError as e:
                errors.append(f"{base}: {e}")
        time.sleep(15 * (attempt + 1))
    sys.exit(f"download failed: {path}: {errors[-2:]}")


def read_structure(path: Path):
    from ase import Atoms
    from ase.io import read

    atoms = read(path)
    if path.suffix.lower() != ".cif":
        return atoms
    # CIF files usually hold the conventional cell; reduce it to the primitive one.
    import spglib

    cell = (atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers)
    prim = spglib.standardize_cell(cell, to_primitive=True, no_idealize=False, symprec=1e-3)
    if prim is None:
        return atoms
    lattice, scaled, numbers = prim
    return Atoms(numbers=numbers, cell=lattice, scaled_positions=scaled, pbc=True)


def pseudo_kind(upf: Path) -> str:
    """Return NC, US or PAW from a UPF header (v1 or v2)."""
    head = upf.read_text(errors="replace")[:20000]
    m = re.search(r'pseudo_type\s*=\s*"\s*(\w+)', head, re.I)
    if m:
        kind = m.group(1).upper()
    else:
        block = head.split("<PP_HEADER>", 1)[-1].splitlines()[:4]
        kind = next((k for line in block for k in ("PAW", "US", "NC", "SL") if f" {k} " in f" {line} "), "NC")
    return {"SL": "NC", "USPP": "US"}.get(kind, kind)


def kmesh(cell, spacing: float) -> list[int]:
    """Mesh with at most `spacing` (1/Angstrom, 2*pi included) between k-points."""
    rec = cell.reciprocal() * 2 * math.pi
    return [max(1, math.ceil(float((sum(x * x for x in b)) ** 0.5) / spacing)) for b in rec]


def pw_input(p: dict, pseudo_dir: Path, outdir: Path) -> str:
    species = p["species"]
    nat = len(p["symbols"])
    lines = [
        "&CONTROL",
        f"  calculation = '{p['calculation']}'",
        "  prefix = 'pw'",
        f"  outdir = '{outdir}'",
        f"  pseudo_dir = '{pseudo_dir}'",
        "  tprnfor = .true.",
        "  tstress = .true.",
        "  disk_io = 'nowf'",
        "/",
        "&SYSTEM",
        "  ibrav = 0",
        f"  nat = {nat}",
        f"  ntyp = {len(species)}",
        f"  ecutwfc = {p['ecutwfc']:.4f}",
        f"  ecutrho = {p['ecutrho']:.4f}",
    ]
    if p["occupations"] == "fixed":
        lines.append("  occupations = 'fixed'")
    else:
        lines += ["  occupations = 'smearing'", f"  smearing = '{p['smearing']}'", f"  degauss = {p['degauss']:.6f}"]
    lines += [
        "/",
        "&ELECTRONS",
        # Tight per-atom threshold: the sweep compares energies to 0.1 meV/atom.
        f"  conv_thr = {1e-10 * nat:.3e}",
        "  electron_maxstep = 200",
        "/",
    ]
    if p["calculation"] == "relax":
        lines += ["&IONS", "/"]
    lines += [
        "ATOMIC_SPECIES",
    ]
    lines += [f"  {e} {s['mass']:.4f} {s['upf']}" for e, s in species.items()]
    lines.append("CELL_PARAMETERS angstrom")
    lines += ["  " + " ".join(f"{x:.10f}" for x in v) for v in p["cell"]]
    lines.append("ATOMIC_POSITIONS angstrom")
    lines += [f"  {s} " + " ".join(f"{x:.10f}" for x in r) for s, r in zip(p["symbols"], p["positions"])]
    lines.append("K_POINTS automatic")
    lines.append("  " + " ".join(map(str, p["kmesh"])) + " 0 0 0")
    return "\n".join(lines) + "\n"


def parse_pw(text: str, nat: int, calculation: str = "scf") -> dict:
    res = {"converged": "convergence has been achieved" in text and "convergence NOT achieved" not in text}
    if calculation == "relax":
        # A fixed-cell relax counts only when BFGS itself finished.
        res["converged"] = res["converged"] and ("bfgs converged" in text or "End of BFGS Geometry Optimization" in text)
    energies = re.findall(r"^!\s+total energy\s+=\s+(-?[\d.]+)\s+Ry", text, re.M)
    if energies:
        res["energy_ry"] = float(energies[-1])
    forces = re.findall(r"atom\s+\d+\s+type\s+\d+\s+force\s+=\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)", text)
    if len(forces) >= nat:
        res["forces_ev_a"] = [[float(x) * RY_BOHR_EV_A for x in f] for f in forces[:nat]]
    m = re.search(r"total\s+stress.*P=\s*(-?[\d.]+)\n((?:.*\n){3})", text)
    if m:
        res["pressure_kbar"] = float(m.group(1))
        res["stress_kbar"] = [[float(x) for x in line.split()[3:6]] for line in m.group(2).splitlines()]
    m = re.search(r"number of k points=\s*(\d+)", text)
    if m:
        res["nks"] = int(m.group(1))
    m = re.search(r"PWSCF\s+:.*?([\d.hms ]+)WALL", text)
    if m:
        res["wall"] = m.group(1).strip()
    m = re.search(r"convergence has been achieved in\s+(\d+)\s+iterations", text)
    if m:
        res["scf_iterations"] = int(m.group(1))
    m = re.search(r"Estimated max dynamical RAM per process >\s+([\d.]+\s+\w+)", text)
    if m:
        res["ram_per_process"] = m.group(1)
    return res


OVERRIDE_KEYS = {"occupations", "smearing", "degauss"}


def overrides(path: Path) -> dict:
    """Optional <name>.json next to a structure: its own occupations, smearing and degauss."""
    side = path.with_suffix(".json")
    if not side.exists():
        return {}
    data = json.loads(side.read_text())
    bad = set(data) - OVERRIDE_KEYS
    if bad or data.get("occupations", "smearing") not in ("smearing", "fixed"):
        sys.exit(f"{side.name}: only occupations (smearing or fixed), smearing and degauss are allowed")
    return data


def ecut_value(text: str, sssp: float) -> float:
    """`sssp`, `sssp*F` (a multiple of the largest SSSP cutoff) or a number in Ry."""
    m = re.fullmatch(r"\s*sssp\s*(?:\*\s*([\d.]+))?\s*", text.lower())
    value = sssp * float(m.group(1) or 1) if m else float(text)
    if value < 10:
        sys.exit(f"ecutwfc {value:g} Ry is too low")
    return value


def setup(a: argparse.Namespace) -> None:
    # <name>.json files are per-structure settings, not structures.
    files = sorted(p for p in Path(a.structures).iterdir() if p.is_file() and not p.name.startswith(".") and p.suffix.lower() != ".json")
    if not files:
        sys.exit("the structures folder has no structure files")
    if not 5 <= a.points <= 15:
        sys.exit("give 5-15 volume points")
    if not 0.01 <= a.volume_range <= 0.3:
        sys.exit("the volume range must be 0.01-0.3 (a fraction of the input volume)")
    structures = {}
    for f in files:
        conventional = None
        if f.suffix.lower() == ".cif":
            from ase.io import read

            conventional = read(f).cell.cellpar().tolist()
        atoms = read_structure(f)
        if not atoms.pbc.all() or atoms.cell.volume < 1:
            sys.exit(f"{f.name}: needs a periodic 3D cell")
        if len(atoms) > 64:
            sys.exit(f"{f.name}: {len(atoms)} atoms; this flow takes up to 64 atoms per cell")
        name = re.sub(r"[^A-Za-z0-9_.-]", "_", f.stem)
        if name in structures:
            sys.exit(f"two structures named {name}")
        structures[name] = (f, atoms, conventional)

    library = f"SSSP_{SSSP_VERSION}_PBE_{a.library}"
    table = json.loads(fetch(f"{library}.json"))
    elements = sorted({s for _, atoms, _ in structures.values() for s in atoms.get_chemical_symbols()})
    missing = [e for e in elements if e not in table]
    if missing:
        sys.exit(f"{library} has no pseudopotential for {missing}")
    wanted = {table[e]["filename"]: e for e in elements}
    pseudo_dir = Path(a.out_pseudos)
    pseudo_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(fetch(f"{library}.tar.gz")), mode="r:gz") as tar:
        for member in tar.getmembers():
            base = Path(member.name).name
            if member.isfile() and base in wanted:
                data = tar.extractfile(member).read()
                if hashlib.md5(data).hexdigest() != table[wanted[base]]["md5"]:
                    sys.exit(f"{base}: md5 does not match the SSSP table")
                (pseudo_dir / base).write_bytes(data)
    if set(wanted) - {p.name for p in pseudo_dir.iterdir()}:
        sys.exit("some pseudopotentials were not found in the SSSP archive")
    kinds = {e: pseudo_kind(pseudo_dir / table[e]["filename"]) for e in elements}

    out = Path(a.out_points)
    out.mkdir(parents=True, exist_ok=True)
    fractions = [1 - a.volume_range + 2 * a.volume_range * i / (a.points - 1) for i in range(a.points)]
    summary = {"library": library, "calculation": a.calculation, "structures": {}}
    for name, (f, atoms, conventional) in structures.items():
        els = sorted(set(atoms.get_chemical_symbols()))
        # auto: the largest SSSP ratio of the structure's elements (8 for most US/PAW, 12 for Fe and Mn, 4 for NC).
        dual = max(4.0, float(a.dual) if a.dual != "auto" else max(table[e]["cutoff_rho"] / table[e]["cutoff_wfc"] for e in els))
        ecut = ecut_value(a.ecutwfc, max(table[e]["cutoff_wfc"] for e in els))
        ecutrho = ecut * dual
        occ = {"occupations": a.occupations, "smearing": a.smearing, "degauss": a.degauss, **overrides(f)}
        mesh = kmesh(atoms.cell, a.kspacing)
        for frac in fractions:
            scaled = atoms.copy()
            scaled.set_cell(atoms.cell * frac ** (1 / 3), scale_atoms=True)
            point = {
                "structure": name,
                "calculation": a.calculation,
                "volume_fraction": frac,
                "symbols": scaled.get_chemical_symbols(),
                "cell": scaled.cell.tolist(),
                "positions": scaled.positions.tolist(),
                "species": {e: {"upf": table[e]["filename"], "mass": float(atoms[atoms.get_chemical_symbols().index(e)].mass)} for e in els},
                **occ,
                "ecutwfc": ecut,
                "ecutrho": ecutrho,
                "kmesh": mesh,
            }
            (out / f"{name}__v_{frac:.4f}.json").write_text(json.dumps(point))
        summary["structures"][name] = {
            "file": f.name,
            "formula": atoms.get_chemical_formula(),
            "natoms": len(atoms),
            "input_volume_a3": atoms.cell.volume,
            "input_cellpar": atoms.cell.cellpar().tolist(),
            "cif_conventional_cellpar": conventional,
            "pseudos": {e: {"file": table[e]["filename"], "type": kinds[e]} for e in els},
            "ecutwfc": ecut,
            "ecutrho": ecutrho,
            "kmesh": mesh,
            **occ,
        }
        print(f"{name}: {atoms.get_chemical_formula()}, {a.points} volumes {fractions[0]:.3f}-{fractions[-1]:.3f}, {ecut:g}/{ecutrho:g} Ry, k {mesh}, {occ['occupations']}")
    Path(a.out_setup).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out_setup).write_text(json.dumps(summary, indent=2))


def run(a: argparse.Namespace) -> None:
    p = json.loads(Path(a.point).read_text())
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    scratch = out / "tmp"
    inp = out / "pw.in"
    inp.write_text(pw_input(p, Path(a.pseudos).resolve(), scratch.resolve()))
    np_ = max(1, a.np)
    # k-point pools: near-linear scaling when every pool has k-points to work on.
    nk = np_ if math.prod(p["kmesh"]) >= 8 * np_ else 1
    t0 = time.time()
    with open(out / "pw.out", "w") as log:
        proc = subprocess.run(["mpiexec", "-n", str(np_), "pw.x", "-nk", str(nk), "-in", str(inp)], stdout=log, stderr=subprocess.STDOUT, cwd=out)
    elapsed = time.time() - t0
    shutil.rmtree(scratch, ignore_errors=True)
    res = parse_pw((out / "pw.out").read_text(errors="replace"), len(p["symbols"]), p["calculation"])
    vol = abs(
        float(
            sum(
                p["cell"][0][i] * (p["cell"][1][(i + 1) % 3] * p["cell"][2][(i + 2) % 3] - p["cell"][1][(i + 2) % 3] * p["cell"][2][(i + 1) % 3])
                for i in range(3)
            )
        )
    )
    point = {k: p[k] for k in ("structure", "calculation", "volume_fraction", "ecutwfc", "ecutrho", "kmesh")}
    point.update(volume_a3=vol, natoms=len(p["symbols"]), mpi_ranks=np_, pools=nk, seconds=round(elapsed, 2), exit_code=proc.returncode, **res)
    (out / "point.json").write_text(json.dumps(point, indent=2))
    print(json.dumps({k: point.get(k) for k in ("structure", "volume_fraction", "volume_a3", "energy_ry", "pressure_kbar", "converged", "seconds")}))
    if proc.returncode != 0 or "energy_ry" not in res or not res["converged"]:
        # Keep going: the report lists failed points instead of losing the sweep.
        print(f"pw.x did not finish a converged SCF (exit {proc.returncode}); see pw.out", file=sys.stderr)


def fit_bm3(volumes: list[float], energies: list[float]) -> dict:
    """Third-order Birch-Murnaghan: E is a cubic polynomial in x = V^(-2/3)."""
    import numpy as np

    v = np.asarray(volumes, float)
    e = np.asarray(energies, float)
    poly = np.polynomial.Polynomial.fit(v ** (-2 / 3), e, 3).convert()
    d1, d2 = poly.deriv(1), poly.deriv(2)
    roots = [r.real for r in d1.roots() if abs(r.imag) < 1e-12 and r.real > 0 and d2(r.real) > 0]
    if not roots:
        raise ValueError("no minimum: the volumes do not bracket the equilibrium")
    x0 = min(roots, key=lambda x: abs(x**-1.5 - v.mean()))
    v0 = x0**-1.5

    def energy(vol):
        return poly(vol ** (-2 / 3))

    def pressure(vol, h=1e-4):
        return -(energy(vol * (1 + h)) - energy(vol * (1 - h))) / (2 * h * vol)

    def bulk(vol, h=1e-4):
        return -vol * (pressure(vol * (1 + h)) - pressure(vol * (1 - h))) / (2 * h * vol)

    b0 = bulk(v0)
    h = 2e-3
    db_dp = (bulk(v0 * (1 - h)) - bulk(v0 * (1 + h))) / (pressure(v0 * (1 - h)) - pressure(v0 * (1 + h)))
    resid = e - energy(v)
    return {
        "V0_a3": float(v0),
        "E0_ev": float(energy(v0)),
        "B0_gpa": float(b0 * EV_A3_GPA),
        "B0_prime": float(db_dp),
        "rms_residual_mev": float(1000 * np.sqrt(np.mean(resid**2))),
        "inside_range": bool(v.min() < v0 < v.max()),
        "energy": energy,
        "pressure": pressure,
    }


def report(a: argparse.Namespace) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    info = json.loads(Path(a.setup).read_text())
    points = [json.loads(f.read_text()) for f in Path(a.runs).rglob("point.json")]
    failed = sorted(f"{p['structure']} V/V_in={p['volume_fraction']:.4f}" for p in points if not p.get("converged") or "energy_ry" not in p)
    names = list(info["structures"])
    fig, axes = plt.subplots(len(names), 2, figsize=(10, 3.4 * len(names)), squeeze=False)
    results, rows = {}, []
    for i, name in enumerate(names):
        s = info["structures"][name]
        pts = sorted((p for p in points if p["structure"] == name and p.get("converged") and "energy_ry" in p), key=lambda p: p["volume_a3"])
        n = s["natoms"]
        for p in pts:
            rows.append(
                {
                    "structure": name,
                    "volume_fraction": p["volume_fraction"],
                    "volume_a3_per_atom": p["volume_a3"] / n,
                    "energy_ev_per_atom": p["energy_ry"] * RY_EV / n,
                    "pressure_kbar": p.get("pressure_kbar"),
                    "scf_iterations": p.get("scf_iterations"),
                    "seconds": p["seconds"],
                }
            )
        if len(pts) < 5:
            results[name] = {"error": f"only {len(pts)} converged points; need 5"}
            continue
        vols = [p["volume_a3"] / n for p in pts]
        ens = [p["energy_ry"] * RY_EV / n for p in pts]
        try:
            fit = fit_bm3(vols, ens)
        except ValueError as e:
            results[name] = {"error": str(e)}
            continue
        scale = (fit["V0_a3"] / (s["input_volume_a3"] / n)) ** (1 / 3)
        res = {k: v for k, v in fit.items() if k not in ("energy", "pressure")}
        res.update(formula=s["formula"], natoms=n, ecutwfc=s["ecutwfc"], ecutrho=s["ecutrho"], kmesh="x".join(map(str, s["kmesh"])), pseudos=s["pseudos"], occupations=s["occupations"], smearing=s["smearing"], degauss_ry=s["degauss"])
        res["cell_lengths_at_V0_a"] = [round(x * scale, 5) for x in s["input_cellpar"][:3]]
        if s.get("cif_conventional_cellpar"):
            res["conventional_lengths_at_V0_a"] = [round(x * scale, 5) for x in s["cif_conventional_cellpar"][:3]]
        # Stress-derived pressure against -dE/dV of the fit: a large gap means the cutoff is too low (Pulay stress).
        gaps = [abs(p["pressure_kbar"] / 10 - fit["pressure"](p["volume_a3"] / n) * EV_A3_GPA) for p in pts if p.get("pressure_kbar") is not None]
        res["max_pressure_gap_gpa"] = round(max(gaps), 3) if gaps else None
        results[name] = res
        grid = np.linspace(min(vols), max(vols), 200)
        ax = axes[i][0]
        ax.plot(vols, [1000 * (x - fit["E0_ev"]) for x in ens], "o", color="#2b6cb0", label="pw.x")
        ax.plot(grid, [1000 * (fit["energy"](g) - fit["E0_ev"]) for g in grid], "-", color="#c53030", lw=1, label="Birch-Murnaghan")
        ax.axvline(fit["V0_a3"], color="#2f855a", lw=1)
        ax.set_xlabel("Volume (Å³/atom)")
        ax.set_ylabel("E - E0 (meV/atom)")
        ax.set_title(f"{name} ({s['formula']}): V0 {fit['V0_a3']:.3f} Å³/atom, B0 {fit['B0_gpa']:.1f} GPa", fontsize=10)
        ax.legend(fontsize=7)
        ax = axes[i][1]
        ax.plot(vols, [p.get("pressure_kbar", float("nan")) / 10 for p in pts], "o", color="#2b6cb0", label="stress (pw.x)")
        ax.plot(grid, [fit["pressure"](g) * EV_A3_GPA for g in grid], "-", color="#c53030", lw=1, label="-dE/dV (fit)")
        ax.axhline(0, color="#999", lw=0.5)
        ax.set_xlabel("Volume (Å³/atom)")
        ax.set_ylabel("Pressure (GPa)")
        ax.legend(fontsize=7)
    fig.tight_layout()
    png = Path(a.out_png)
    png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png, dpi=110)
    with open(a.out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ["structure"])
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in r.items()})
    out = {
        "failed_points": failed,
        "library": info["library"],
        "calculation": info["calculation"],
        "structures": results,
    }
    Path(a.out_json).write_text(json.dumps(out, indent=2))

    html = [
        "<!doctype html><meta charset='utf-8'><title>QE equation of state</title>",
        "<style>body{font-family:system-ui,sans-serif;margin:2em;max-width:1100px}table{border-collapse:collapse;font-size:13px;margin:1em 0}"
        "td,th{border:1px solid #ccc;padding:3px 7px;text-align:right}th{background:#f4f4f4}</style>",
        "<h1>Quantum ESPRESSO equation of state</h1>",
        f"<p>Pseudopotentials: {info['library']} (Materials Cloud Archive). {info['calculation']} at each volume. Third-order Birch-Murnaghan fit.</p>",
        "<table><tr><th>structure</th><th>V0 (Å³/atom)</th><th>E0 (eV/atom)</th><th>B0 (GPa)</th><th>B0'</th><th>lengths at V0 (Å)</th><th>fit rms (meV/atom)</th><th>max |P_stress − P_fit| (GPa)</th><th>cutoffs (Ry), k-mesh</th></tr>",
    ]
    for name, r in results.items():
        if "error" in r:
            html.append(f"<tr><td>{name}</td><td colspan='8' style='text-align:left'>{r['error']}</td></tr>")
            continue
        lengths = r.get("conventional_lengths_at_V0_a") or r["cell_lengths_at_V0_a"]
        flag = "" if r["inside_range"] else " (outside the volume range)"
        html.append(
            f"<tr><td>{name} ({r['formula']})</td><td>{r['V0_a3']:.3f}{flag}</td><td>{r['E0_ev']:.4f}</td><td>{r['B0_gpa']:.1f}</td><td>{r['B0_prime']:.2f}</td>"
            f"<td>{', '.join(f'{x:.4f}' for x in lengths)}</td><td>{r['rms_residual_mev']:.3f}</td><td>{r['max_pressure_gap_gpa']}</td><td>{r['ecutwfc']:g}/{r['ecutrho']:g}, {r['kmesh']}, {r['occupations']}</td></tr>"
        )
    html.append("</table>")
    if failed:
        html.append("<p><b>Points without a converged SCF (left out):</b> " + "; ".join(failed) + "</p>")
    html.append(f"<img alt='equation of state plots' style='max-width:100%' src='data:image/png;base64,{base64.b64encode(png.read_bytes()).decode()}'>")
    Path(a.out_html).write_text("\n".join(html))
    print(json.dumps(out, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("setup")
    s.add_argument("--structures", required=True)
    s.add_argument("--library", choices=["efficiency", "precision"], default="efficiency")
    s.add_argument("--ecutwfc", default="sssp*2")
    s.add_argument("--dual", default="auto")
    s.add_argument("--kspacing", type=float, required=True)
    s.add_argument("--points", type=lambda x: int(float(x)), default=7)
    s.add_argument("--volume-range", type=float, default=0.06)
    s.add_argument("--calculation", choices=["scf", "relax"], default="scf")
    s.add_argument("--occupations", choices=["smearing", "fixed"], default="smearing")
    s.add_argument("--smearing", default="mv")
    s.add_argument("--degauss", type=float, default=0.02)
    s.add_argument("--out-pseudos", required=True)
    s.add_argument("--out-points", required=True)
    s.add_argument("--out-setup", required=True)
    r = sub.add_parser("run")
    r.add_argument("--point", required=True)
    r.add_argument("--pseudos", required=True)
    r.add_argument("--np", type=int, default=int(os.environ.get("NPROC", "2")))
    r.add_argument("--out", required=True)
    p = sub.add_parser("report")
    p.add_argument("--setup", required=True)
    p.add_argument("--runs", required=True)
    p.add_argument("--out-csv", required=True)
    p.add_argument("--out-json", required=True)
    p.add_argument("--out-png", required=True)
    p.add_argument("--out-html", required=True)
    a = ap.parse_args()
    {"setup": setup, "run": run, "report": report}[a.cmd](a)


if __name__ == "__main__":
    main()

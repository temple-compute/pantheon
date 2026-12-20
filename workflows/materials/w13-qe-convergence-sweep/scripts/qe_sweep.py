"""Quantum ESPRESSO convergence sweep: setup, one SCF point, report.

setup   read every structure, fetch the SSSP pseudopotentials it needs from the
        Materials Cloud Archive, and write one point file per ecutwfc value
        and per k-point spacing.
run     write the pw.x input of one point, run it with mpiexec and keep the
        energy, forces, stress and timing.
report  per structure, compare every point with the densest setting, pick the
        cheapest cutoff and k-mesh within the thresholds, and write the CSV,
        JSON, plot and HTML report.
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
SSSP_MIRRORS = (
    "https://archive.materialscloud.org/api/records/rcyfm-68h65/files",
    "https://materialscloud-archive-failover.cineca.it/api/records/rcyfm-68h65/files",
)
SSSP_VERSION = "1.3.0"
MAX_POINTS = 24


def numbers(text: str) -> list[float]:
    return [float(t) for t in re.split(r"[\s,;]+", text.strip()) if t]


def ecut_tokens(text: str) -> list[str]:
    """Cutoff list entries: a number in Ry, `sssp`, or `sssp*F` (F times the structure's SSSP cutoff)."""
    tokens = [t for t in re.split(r"[\s,;]+", text.strip().lower()) if t]
    for t in tokens:
        if not re.fullmatch(r"\d+(\.\d+)?|sssp(\*\d+(\.\d+)?)?", t):
            sys.exit(f"ecutwfc entry {t!r}: give a number, sssp or sssp*F")
    return tokens


def ecut_value(token: str, sssp_wfc: float) -> float:
    if token.startswith("sssp"):
        factor = float(token.split("*", 1)[1]) if "*" in token else 1.0
        return round(sssp_wfc * factor, 1)
    return float(token)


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


def setup(a: argparse.Namespace) -> None:
    # <name>.json files are per-structure settings, not structures.
    files = sorted(p for p in Path(a.structures).iterdir() if p.is_file() and not p.name.startswith(".") and p.suffix.lower() != ".json")
    if not files:
        sys.exit("the structures folder has no structure files")
    ecut_list = ecut_tokens(a.ecutwfc)
    spacings = sorted(set(numbers(a.kspacing)), reverse=True)
    if not 2 <= len(set(ecut_list)) <= MAX_POINTS:
        sys.exit(f"give 2-{MAX_POINTS} ecutwfc values")
    if not 2 <= len(spacings) <= MAX_POINTS or min(spacings) <= 0.02:
        sys.exit(f"give 2-{MAX_POINTS} k-point spacings above 0.02 1/A")
    if a.kspacing_for_ecut <= 0.02:
        sys.exit("the k-point spacing of the cutoff sweep must be above 0.02 1/A")

    structures, structure_files = {}, {}
    for f in files:
        atoms = read_structure(f)
        if not atoms.pbc.all() or atoms.cell.volume < 1:
            sys.exit(f"{f.name}: needs a periodic 3D cell")
        if len(atoms) > 64:
            sys.exit(f"{f.name}: {len(atoms)} atoms; this flow takes up to 64 atoms per cell")
        name = re.sub(r"[^A-Za-z0-9_.-]", "_", f.stem)
        if name in structures:
            sys.exit(f"two structures named {name}")
        structures[name] = atoms
        structure_files[name] = f

    library = f"SSSP_{SSSP_VERSION}_PBE_{a.library}"
    table = json.loads(fetch(f"{library}.json"))
    elements = sorted({s for atoms in structures.values() for s in atoms.get_chemical_symbols()})
    missing = [e for e in elements if e not in table]
    if missing:
        sys.exit(f"{library} has no pseudopotential for {missing}")
    wanted = {table[e]["filename"]: e for e in elements}

    pseudo_dir = Path(a.out_pseudos)
    pseudo_dir.mkdir(parents=True, exist_ok=True)
    tarball = fetch(f"{library}.tar.gz")
    with tarfile.open(fileobj=io.BytesIO(tarball), mode="r:gz") as tar:
        for member in tar.getmembers():
            base = Path(member.name).name
            if member.isfile() and base in wanted:
                data = tar.extractfile(member).read()
                if hashlib.md5(data).hexdigest() != table[wanted[base]]["md5"]:
                    sys.exit(f"{base}: md5 does not match the SSSP table")
                (pseudo_dir / base).write_bytes(data)
    got = {p.name for p in pseudo_dir.iterdir()}
    if set(wanted) - got:
        sys.exit(f"not found in the SSSP archive: {sorted(set(wanted) - got)}")
    kinds = {e: pseudo_kind(pseudo_dir / table[e]["filename"]) for e in elements}

    out = {"ecut": Path(a.out_ecut_points), "k": Path(a.out_k_points)}
    for d in out.values():
        d.mkdir(parents=True, exist_ok=True)
    summary = {
        "library": library,
        "library_url": f"{SSSP_MIRRORS[0]}/{library}.tar.gz/content",
        "thresholds": {"energy_mev_atom": a.e_tol, "force_mev_a": a.f_tol, "stress_kbar": a.s_tol},
        "structures": {},
    }
    for name, atoms in structures.items():
        els = sorted(set(atoms.get_chemical_symbols()))
        sssp_wfc = max(table[e]["cutoff_wfc"] for e in els)
        sssp_rho = max(table[e]["cutoff_rho"] for e in els)
        # auto: the largest SSSP ratio of the structure's elements (8 for most US/PAW, 12 for Fe and Mn, 4 for NC).
        dual = max(4.0, float(a.dual) if a.dual != "auto" else max(table[e]["cutoff_rho"] / table[e]["cutoff_wfc"] for e in els))
        ecuts = sorted({ecut_value(t, sssp_wfc) for t in ecut_list})
        if min(ecuts) < 10:
            sys.exit(f"{name}: ecutwfc values must be at least 10 Ry")
        ecut_for_k = sssp_wfc if a.ecut_for_k == "sssp" else float(a.ecut_for_k)
        occ = {"occupations": a.occupations, "smearing": a.smearing, "degauss": a.degauss, **overrides(structure_files[name])}
        base = {
            "structure": name,
            "symbols": atoms.get_chemical_symbols(),
            "cell": atoms.cell.tolist(),
            "positions": atoms.positions.tolist(),
            "species": {e: {"upf": table[e]["filename"], "mass": float(atoms[atoms.get_chemical_symbols().index(e)].mass)} for e in els},
            **occ,
        }
        k_fixed = kmesh(atoms.cell, a.kspacing_for_ecut)
        for ec in ecuts:
            point = {**base, "sweep": "ecut", "ecutwfc": ec, "ecutrho": ec * dual, "kmesh": k_fixed}
            (out["ecut"] / f"{name}__ecut_{ec:g}.json").write_text(json.dumps(point))
        meshes = []
        for sp in spacings:
            mesh = kmesh(atoms.cell, sp)
            if mesh not in [m for m, _ in meshes]:
                meshes.append((mesh, sp))
        for mesh, sp in meshes:
            point = {**base, "sweep": "k", "kspacing": sp, "ecutwfc": ecut_for_k, "ecutrho": ecut_for_k * dual, "kmesh": mesh}
            (out["k"] / f"{name}__k_{'x'.join(map(str, mesh))}.json").write_text(json.dumps(point))
        summary["structures"][name] = {
            "file": structure_files[name].name,
            **occ,
            "formula": atoms.get_chemical_formula(),
            "natoms": len(atoms),
            "pseudos": {e: {"file": table[e]["filename"], "type": kinds[e]} for e in els},
            "dual": dual,
            "sssp_cutoff_wfc": sssp_wfc,
            "sssp_cutoff_rho": sssp_rho,
            "ecutwfc_values": ecuts,
            "reference_below_sssp": max(ecuts) < sssp_wfc,
            "ecut_sweep_kmesh": k_fixed,
            "k_sweep_ecutwfc": ecut_for_k,
        }
        print(f"{name}: {atoms.get_chemical_formula()}, cutoffs {ecuts} Ry at k {k_fixed}, {len(meshes)} meshes at {ecut_for_k:g} Ry, dual {dual:g}, {occ['occupations']}")
    Path(a.out_setup).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out_setup).write_text(json.dumps(summary, indent=2))


def pw_input(p: dict, pseudo_dir: Path, outdir: Path) -> str:
    species = p["species"]
    nat = len(p["symbols"])
    lines = [
        "&CONTROL",
        "  calculation = 'scf'",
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


def parse_pw(text: str, nat: int) -> dict:
    res = {"converged": "convergence has been achieved" in text and "convergence NOT achieved" not in text}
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
    cmd = ["mpiexec", "-n", str(np_), "pw.x", "-nk", str(nk), "-in", str(inp)]
    t0 = time.time()
    with open(out / "pw.out", "w") as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=out)
    elapsed = time.time() - t0
    shutil.rmtree(scratch, ignore_errors=True)
    text = (out / "pw.out").read_text(errors="replace")
    res = parse_pw(text, len(p["symbols"]))
    point = {k: p[k] for k in ("structure", "sweep", "ecutwfc", "ecutrho", "kmesh", "occupations", "smearing", "degauss")}
    point.update(kspacing=p.get("kspacing"), natoms=len(p["symbols"]), mpi_ranks=np_, pools=nk, seconds=round(elapsed, 2), exit_code=proc.returncode, **res)
    (out / "point.json").write_text(json.dumps(point, indent=2))
    print(json.dumps({k: point.get(k) for k in ("structure", "sweep", "ecutwfc", "kmesh", "energy_ry", "converged", "seconds")}))
    if proc.returncode != 0 or "energy_ry" not in res or not res["converged"]:
        # Keep going: the report lists failed points instead of losing the sweep.
        print(f"pw.x did not finish a converged SCF (exit {proc.returncode}); see pw.out", file=sys.stderr)


def max_force_diff(a: list, b: list) -> float:
    return max((math.dist(x, y) for x, y in zip(a, b)), default=0.0)


def max_stress_diff(a: list, b: list) -> float:
    return max(abs(x - y) for ra, rb in zip(a, b) for x, y in zip(ra, rb))


def pick(rows: list[dict], th: dict) -> dict | None:
    """Cheapest row from which every denser row is also within all thresholds."""
    ok = [
        r["energy_err_mev_atom"] <= th["energy_mev_atom"] and r["force_err_mev_a"] <= th["force_mev_a"] and r["stress_err_kbar"] <= th["stress_kbar"]
        for r in rows
    ]
    for i in range(len(rows)):
        if all(ok[i:]):
            return rows[i]
    return None


def report(a: argparse.Namespace) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    setup_info = json.loads(Path(a.setup).read_text())
    th = setup_info["thresholds"]
    points = []
    for d in (Path(a.ecut_runs), Path(a.k_runs)):
        points += [json.loads(f.read_text()) for f in d.rglob("point.json")]
    if not points:
        sys.exit("no finished points")

    def complete(p: dict) -> bool:
        # A point without energy, forces or stress cannot be compared: count it as failed, never as zero error.
        return bool(p.get("converged")) and all(k in p for k in ("energy_ry", "forces_ev_a", "stress_kbar"))

    failed = sorted(f"{p['structure']} {p['sweep']} ecutwfc={p['ecutwfc']:g} k={'x'.join(map(str, p['kmesh']))}" for p in points if not complete(p))
    rows_out, picks = [], {}
    names = list(setup_info["structures"])
    fig, axes = plt.subplots(len(names), 2, figsize=(10, 3.4 * len(names)), squeeze=False)
    for i, name in enumerate(names):
        info = setup_info["structures"][name]
        picks[name] = {
            "formula": info["formula"],
            "natoms": info["natoms"],
            "pseudos": info["pseudos"],
            "sssp_cutoff_wfc": info["sssp_cutoff_wfc"],
            "sssp_cutoff_rho": info["sssp_cutoff_rho"],
            "dual": info["dual"],
            "reference_below_sssp": info["reference_below_sssp"],
            "occupations": info["occupations"],
            "smearing": info["smearing"],
            "degauss_ry": info["degauss"],
        }
        for j, sweep in enumerate(("ecut", "k")):
            pts = [p for p in points if p["structure"] == name and p["sweep"] == sweep and complete(p)]
            pts.sort(key=lambda p: p["ecutwfc"] if sweep == "ecut" else math.prod(p["kmesh"]))
            ax = axes[i][j]
            if len(pts) < 2:
                picks[name][sweep] = None
                ax.set_axis_off()
                continue
            ref = pts[-1]
            rows = []
            for p in pts:
                row = {
                    "structure": name,
                    "sweep": sweep,
                    "ecutwfc_ry": p["ecutwfc"],
                    "ecutrho_ry": p["ecutrho"],
                    "kmesh": "x".join(map(str, p["kmesh"])),
                    "kspacing_inv_a": p.get("kspacing"),
                    "irreducible_k": p.get("nks"),
                    "energy_ry": p["energy_ry"],
                    "energy_err_mev_atom": abs(p["energy_ry"] - ref["energy_ry"]) * RY_EV * 1000 / p["natoms"],
                    "force_err_mev_a": 1000 * max_force_diff(p["forces_ev_a"], ref["forces_ev_a"]),
                    "stress_err_kbar": max_stress_diff(p["stress_kbar"], ref["stress_kbar"]),
                    "pressure_kbar": p.get("pressure_kbar"),
                    "scf_iterations": p.get("scf_iterations"),
                    "seconds": p["seconds"],
                    "mpi_ranks": p["mpi_ranks"],
                    "pools": p["pools"],
                }
                rows.append(row)
            best = pick(rows[:-1], th) or rows[-1]
            within = pick(rows[:-1], th) is not None
            picks[name][sweep] = {
                "ecutwfc_ry": best["ecutwfc_ry"],
                "ecutrho_ry": best["ecutrho_ry"],
                "kmesh": best["kmesh"],
                "kspacing_inv_a": best["kspacing_inv_a"],
                "converged_within_range": within,
                "reference": {"ecutwfc_ry": ref["ecutwfc"], "kmesh": "x".join(map(str, ref["kmesh"]))},
            }
            for r in rows:
                r["chosen"] = r is best
            rows_out += rows
            x = [r["ecutwfc_ry"] for r in rows] if sweep == "ecut" else list(range(len(rows)))
            y = [max(r["energy_err_mev_atom"], 1e-4) for r in rows[:-1]]
            ax.semilogy(x[:-1], y, "o-", color="#2b6cb0", label="|ΔE| per atom")
            ax.axhline(th["energy_mev_atom"], color="#c53030", ls="--", lw=1, label=f"{th['energy_mev_atom']:g} meV/atom")
            ax.axvline(x[rows.index(best)], color="#2f855a", lw=1, label="chosen")
            if sweep == "ecut":
                ax.set_xlabel(f"ecutwfc (Ry), k {rows[0]['kmesh']}")
            else:
                ax.set_xticks(x, [r["kmesh"] for r in rows], rotation=45, fontsize=7)
                ax.set_xlabel(f"k-mesh, ecutwfc {rows[0]['ecutwfc_ry']:g} Ry")
            ax.set_ylabel("meV/atom vs densest")
            ax.set_title(f"{name} ({info['formula']}): {'cutoff' if sweep == 'ecut' else 'k-points'}", fontsize=10)
            ax.legend(fontsize=7)
    fig.tight_layout()
    png = Path(a.out_png)
    png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png, dpi=110)

    with open(a.out_csv, "w", newline="") as f:
        cols = list(rows_out[0])
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows_out:
            w.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in r.items()})
    result = {
        "failed_points": failed,
        "library": setup_info["library"],
        "thresholds": th,
        "structures": picks,
    }
    Path(a.out_json).write_text(json.dumps(result, indent=2))

    def cell(v):
        return f"{v:.3f}" if isinstance(v, float) else ("" if v is None else str(v))

    html = [
        "<!doctype html><meta charset='utf-8'><title>QE convergence sweep</title>",
        "<style>body{font-family:system-ui,sans-serif;margin:2em;max-width:1100px}table{border-collapse:collapse;font-size:13px;margin:1em 0}"
        "td,th{border:1px solid #ccc;padding:3px 7px;text-align:right}tr.c{background:#e6ffed}th{background:#f4f4f4}</style>",
        "<h1>Quantum ESPRESSO convergence sweep</h1>",
        f"<p>Pseudopotentials: {setup_info['library']} (Materials Cloud Archive). "
        + f"Thresholds against the densest setting: {th['energy_mev_atom']} meV/atom, {th['force_mev_a']} meV/Å, {th['stress_kbar']} kbar.</p>",
    ]
    if failed:
        html.append("<p><b>Points without a converged SCF (left out):</b> " + "; ".join(failed) + "</p>")
    for name, pk in picks.items():
        e, k = pk.get("ecut"), pk.get("k")
        html.append(f"<h2>{name} ({pk['formula']}, {pk['natoms']} atoms)</h2><ul>")
        occ_text = "fixed occupations" if pk["occupations"] == "fixed" else f"smearing {pk['smearing']}, degauss {pk['degauss_ry']} Ry"
        html.append(f"<li>{occ_text}; ecutrho = {pk['dual']:g} × ecutwfc</li>")
        if pk["reference_below_sssp"]:
            html.append(f"<li><b>The largest cutoff tested is below the SSSP value ({pk['sssp_cutoff_wfc']:g} Ry): the reference is not converged. Extend the list.</b></li>")
        if e:
            flag = "" if e["converged_within_range"] else " <b>(not converged below the largest value: extend the list)</b>"
            html.append(
                f"<li>ecutwfc <b>{e['ecutwfc_ry']:g} Ry</b>, ecutrho {e['ecutrho_ry']:g} Ry{flag}. SSSP suggests {pk['sssp_cutoff_wfc']:g}/{pk['sssp_cutoff_rho']:g} Ry.</li>"
            )
        if k:
            flag = "" if k["converged_within_range"] else " <b>(not converged below the densest mesh: extend the list)</b>"
            html.append(f"<li>k-mesh <b>{k['kmesh']}</b> (spacing {k['kspacing_inv_a']} 1/Å){flag}.</li>")
        html.append("</ul>")
        rows = [r for r in rows_out if r["structure"] == name]
        cols = [
            "sweep",
            "ecutwfc_ry",
            "ecutrho_ry",
            "kmesh",
            "irreducible_k",
            "energy_err_mev_atom",
            "force_err_mev_a",
            "stress_err_kbar",
            "pressure_kbar",
            "scf_iterations",
            "seconds",
        ]
        html.append("<table><tr>" + "".join(f"<th>{c}</th>" for c in cols) + "</tr>")
        for r in rows:
            html.append(f"<tr class='{'c' if r['chosen'] else ''}'>" + "".join(f"<td>{cell(r[c])}</td>" for c in cols) + "</tr>")
        html.append("</table>")
    html.append(f"<img alt='convergence plots' style='max-width:100%' src='data:image/png;base64,{base64.b64encode(png.read_bytes()).decode()}'>")
    Path(a.out_html).write_text("\n".join(html))
    print(json.dumps(result, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("setup")
    s.add_argument("--structures", required=True)
    s.add_argument("--library", choices=["efficiency", "precision"], default="efficiency")
    s.add_argument("--ecutwfc", required=True)
    s.add_argument("--kspacing", required=True)
    s.add_argument("--kspacing-for-ecut", type=float, required=True)
    s.add_argument("--ecut-for-k", default="sssp")
    s.add_argument("--dual", default="auto")
    s.add_argument("--occupations", choices=["smearing", "fixed"], default="smearing")
    s.add_argument("--smearing", default="mv")
    s.add_argument("--degauss", type=float, default=0.02)
    s.add_argument("--e-tol", type=float, default=1.0)
    s.add_argument("--f-tol", type=float, default=10.0)
    s.add_argument("--s-tol", type=float, default=1.0)
    s.add_argument("--out-pseudos", required=True)
    s.add_argument("--out-ecut-points", required=True)
    s.add_argument("--out-k-points", required=True)
    s.add_argument("--out-setup", required=True)
    r = sub.add_parser("run")
    r.add_argument("--point", required=True)
    r.add_argument("--pseudos", required=True)
    r.add_argument("--np", type=int, default=int(os.environ.get("NPROC", "2")))
    r.add_argument("--out", required=True)
    p = sub.add_parser("report")
    p.add_argument("--setup", required=True)
    p.add_argument("--ecut-runs", required=True)
    p.add_argument("--k-runs", required=True)
    p.add_argument("--out-csv", required=True)
    p.add_argument("--out-json", required=True)
    p.add_argument("--out-png", required=True)
    p.add_argument("--out-html", required=True)
    a = ap.parse_args()
    {"setup": setup, "run": run, "report": report}[a.cmd](a)


if __name__ == "__main__":
    main()

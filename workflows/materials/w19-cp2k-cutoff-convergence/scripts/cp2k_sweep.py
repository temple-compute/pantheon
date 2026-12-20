"""CP2K cutoff convergence: setup, one point, pick the cutoff, report.

setup   read every structure and write one point file per CUTOFF value at a
        fixed REL_CUTOFF.
run     write the CP2K input of one point, run cp2k.psmp with mpiexec and keep
        the energy, forces, multigrid counts, SCF steps, memory and timing.
pick    per structure, choose the cheapest CUTOFF within the thresholds and
        write one point per REL_CUTOFF value at that CUTOFF.
report  compare every point with the densest setting of its sweep and write
        the CSV, JSON, plot and HTML report.
"""

import argparse
import base64
import csv
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

HA_EV = 27.211386245988
BOHR_A = 0.529177210903
HA_BOHR_EV_A = HA_EV / BOHR_A
MAX_POINTS = 16
OVERRIDE_KEYS = {
    "kspacing",
    "kmesh",
    "smearing",
    "electronic_temperature",
    "basis_set",
    "potential",
    "basis_file",
    "potential_file",
    "uks",
    "multiplicity",
    "charge",
}
NO_FORCE_EV_A = 1e-3


def numbers(text: str) -> list[float]:
    vals = [float(t) for t in re.split(r"[\s,;]+", text.strip()) if t]
    return sorted(set(vals))


def overrides(path: Path) -> dict:
    """Optional <name>.json next to a structure: its own k-points, smearing, basis, potential, files, spin or charge."""
    side = path.with_suffix(".json")
    if not side.exists():
        return {}
    data = json.loads(side.read_text())
    bad = set(data) - OVERRIDE_KEYS
    if bad:
        sys.exit(f"{side.name}: unknown keys {sorted(bad)}; allowed: {sorted(OVERRIDE_KEYS)}")
    return data


def kmesh(cell, spacing: float) -> list[int]:
    """Mesh with at most `spacing` (1/Angstrom, 2*pi included) between k-points; spacing 0 means Gamma only."""
    if spacing <= 0:
        return [1, 1, 1]
    rec = cell.reciprocal() * 2 * math.pi
    return [max(1, math.ceil(float(sum(x * x for x in b)) ** 0.5 / spacing)) for b in rec]


def data_dir() -> Path:
    env = os.environ.get("CP2K_DATA_DIR")
    return Path(env) if env else Path(sys.prefix) / "share" / "cp2k" / "data"


def library(name: str) -> set[tuple[str, str]]:
    """(element, NAME) pairs of every entry header in a CP2K basis or potential file."""
    path = data_dir() / name
    text = path.read_text(errors="replace")
    # A git checkout can hold a symlink as a one-line file naming its target (BASIS_MOLOPT_UZH -> ..._2026.2).
    if len(text) < 200 and text.strip() and "\n" not in text.strip() and (path.parent / text.strip()).is_file():
        text = (path.parent / text.strip()).read_text(errors="replace")
    pairs = set()
    for line in text.splitlines():
        tok = line.split("#", 1)[0].split()
        if len(tok) >= 2 and re.fullmatch(r"[A-Z][a-z]?", tok[0]) and not re.match(r"[-+.\d]", tok[1]):
            pairs.update((tok[0], t.upper()) for t in tok[1:])
    return pairs


def per_element(value, symbols: list[str], what: str) -> dict:
    """One name for every element, or a {element: name} map that must cover every element of the cell."""
    if isinstance(value, str):
        return {el: value for el in symbols}
    if isinstance(value, dict):
        missing = sorted(set(symbols) - set(value))
        if missing:
            raise ValueError(f"{what} has no entry for {', '.join(missing)}")
        return {el: str(value[el]) for el in symbols}
    raise ValueError(f"{what} must be a name or an {{element: name}} map")


def check_names(opts: dict, symbols: list[str]) -> dict:
    """Resolve basis and potential per element and check each name exists in its file; raise ValueError if not."""
    kinds = sorted(set(symbols))
    basis = per_element(opts["basis_set"], kinds, "basis_set")
    pots = per_element(opts["potential"], kinds, "potential")
    for key, names in (("basis_file", basis), ("potential_file", pots)):
        fname = opts[key]
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", fname) or not (data_dir() / fname).is_file():
            raise ValueError(f"{key} {fname} is not a data file shipped with CP2K")
        have = library(fname)
        bad = [f"{el} {n}" for el, n in names.items() if (el, n.upper()) not in have]
        if bad:
            raise ValueError(f"not in {fname}: {'; '.join(bad)}")
    return {"basis_set": basis, "potential": pots}


def setup(a: argparse.Namespace) -> None:
    from ase.io import read

    files = sorted(p for p in Path(a.structures).iterdir() if p.is_file() and not p.name.startswith(".") and p.suffix.lower() != ".json")
    if not files:
        sys.exit("the structures folder has no structure files")
    cutoffs = numbers(a.cutoffs)
    rels = numbers(a.rel_cutoffs)
    if not 2 <= len(cutoffs) <= MAX_POINTS or min(cutoffs) < 50:
        sys.exit(f"give 2-{MAX_POINTS} CUTOFF values of at least 50 Ry")
    if not 2 <= len(rels) <= MAX_POINTS or min(rels) < 10:
        sys.exit(f"give 2-{MAX_POINTS} REL_CUTOFF values of at least 10 Ry")

    out = Path(a.out_points)
    out.mkdir(parents=True, exist_ok=True)
    summary = {
        "thresholds": {"energy_mev_atom": a.e_tol, "force_mev_a": a.f_tol},
        "cutoffs": cutoffs,
        "rel_cutoffs": rels,
        "rel_cutoff_fixed": a.rel_cutoff,
        "ngrids": a.ngrids,
        "xc": a.xc,
        "structures": {},
        "rejected": {},
    }
    for f in files:
        atoms = read(f)
        if not atoms.pbc.all() or atoms.cell.volume < 1:
            sys.exit(f"{f.name}: needs a periodic 3D cell")
        if len(atoms) > 64:
            sys.exit(f"{f.name}: {len(atoms)} atoms; this flow takes up to 64 atoms per cell")
        name = re.sub(r"[^A-Za-z0-9_.-]", "_", f.stem)
        if name in summary["structures"]:
            sys.exit(f"two structures named {name}")
        opts = {
            "kspacing": a.kspacing,
            "smearing": a.smearing == "on",
            "electronic_temperature": a.electronic_temperature,
            "basis_set": a.basis_set,
            "potential": a.potential,
            "basis_file": "BASIS_MOLOPT",
            "potential_file": "GTH_POTENTIALS",
            "uks": False,
            "multiplicity": 0,
            "charge": 0,
            **overrides(f),
        }
        try:
            names = check_names(opts, atoms.get_chemical_symbols())
            if opts.get("kmesh") is not None:
                km = opts["kmesh"]
                if not (isinstance(km, list) and len(km) == 3 and all(isinstance(n, int) and n >= 1 for n in km)):
                    raise ValueError("kmesh must be three positive integers")
        except ValueError as e:
            # One structure with a bad setting is left out and listed; the rest of the folder runs.
            summary["rejected"][name] = f"{f.name}: {e}"
            print(f"{name}: left out: {e}", file=sys.stderr)
            continue
        opts.update(names)
        mesh = opts["kmesh"] if opts.get("kmesh") is not None else kmesh(atoms.cell, float(opts["kspacing"]))
        gamma = mesh == [1, 1, 1]
        # OT needs Gamma only and no smearing; everything else goes through diagonalization.
        scf = "ot" if gamma and not opts["smearing"] else "diagonalization"
        base = {
            "structure": name,
            "symbols": atoms.get_chemical_symbols(),
            "cell": atoms.cell.tolist(),
            "positions": atoms.positions.tolist(),
            "kmesh": mesh,
            "scf": scf,
            "xc": a.xc,
            "ngrids": a.ngrids,
            **opts,
        }
        for c in cutoffs:
            point = {**base, "sweep": "cutoff", "cutoff": c, "rel_cutoff": a.rel_cutoff}
            (out / f"{name}__cutoff_{c:g}.json").write_text(json.dumps(point))
        summary["structures"][name] = {"file": f.name, "formula": atoms.get_chemical_formula(), "natoms": len(atoms), "base": base}
        print(f"{name}: {atoms.get_chemical_formula()}, CUTOFF {cutoffs} Ry at REL_CUTOFF {a.rel_cutoff:g}, k {mesh}, {scf}")
    if not summary["structures"]:
        sys.exit("no structure passed the checks: " + "; ".join(summary["rejected"].values()))
    Path(a.out_setup).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out_setup).write_text(json.dumps(summary, indent=2))


def cp2k_input(p: dict) -> str:
    kinds = sorted(set(p["symbols"]))
    nat = len(p["symbols"])
    lines = [
        "&GLOBAL",
        "  PROJECT point",
        "  RUN_TYPE ENERGY_FORCE",
        "  PRINT_LEVEL MEDIUM",
        "&END GLOBAL",
        "&FORCE_EVAL",
        "  METHOD QUICKSTEP",
        "  &DFT",
        f"    BASIS_SET_FILE_NAME {p.get('basis_file', 'BASIS_MOLOPT')}",
        f"    POTENTIAL_FILE_NAME {p.get('potential_file', 'GTH_POTENTIALS')}",
        "    &MGRID",
        f"      CUTOFF {p['cutoff']:g}",
        f"      REL_CUTOFF {p['rel_cutoff']:g}",
        f"      NGRIDS {p['ngrids']}",
        "    &END MGRID",
        "    &QS",
        # Tight screening, so grid errors are not hidden by integral thresholds.
        "      EPS_DEFAULT 1.0E-12",
        "    &END QS",
    ]
    if p.get("uks"):
        lines.append("    UKS T")
    if p.get("multiplicity"):
        lines.append(f"    MULTIPLICITY {int(p['multiplicity'])}")
    if p.get("charge"):
        lines.append(f"    CHARGE {int(p['charge'])}")
    if p["kmesh"] != [1, 1, 1]:
        lines += ["    &KPOINTS", "      SCHEME MONKHORST-PACK " + " ".join(map(str, p["kmesh"])), "    &END KPOINTS"]
    lines += ["    &SCF", "      EPS_SCF 1.0E-8", "      SCF_GUESS ATOMIC"]
    if p["scf"] == "ot":
        lines += [
            "      MAX_SCF 50",
            "      &OT ON",
            "        MINIMIZER DIIS",
            "        PRECONDITIONER FULL_SINGLE_INVERSE",
            "      &END OT",
            "      &OUTER_SCF ON",
            "        EPS_SCF 1.0E-8",
            "        MAX_SCF 20",
            "      &END OUTER_SCF",
        ]
    else:
        lines += [
            "      MAX_SCF 200",
            "      &DIAGONALIZATION ON",
            "        ALGORITHM STANDARD",
            "      &END DIAGONALIZATION",
            "      &MIXING ON",
            "        METHOD BROYDEN_MIXING",
            "        ALPHA 0.2",
            "        NBROYDEN 8",
            "      &END MIXING",
        ]
        if p["smearing"]:
            lines += [
                f"      ADDED_MOS {max(8, 2 * nat)}",
                "      &SMEAR ON",
                "        METHOD FERMI_DIRAC",
                f"        ELECTRONIC_TEMPERATURE [K] {p['electronic_temperature']:g}",
                "      &END SMEAR",
            ]
    lines += [
        "    &END SCF",
        "    &XC",
        f"      &XC_FUNCTIONAL {p['xc']}",
        "      &END XC_FUNCTIONAL",
        "    &END XC",
        "  &END DFT",
        "  &SUBSYS",
        "    &CELL",
    ]
    lines += [f"      {ax} " + " ".join(f"{x:.10f}" for x in v) for ax, v in zip("ABC", p["cell"])]
    lines += ["      PERIODIC XYZ", "    &END CELL", "    &COORD"]
    lines += [f"      {s} " + " ".join(f"{x:.10f}" for x in r) for s, r in zip(p["symbols"], p["positions"])]
    lines.append("    &END COORD")
    basis = per_element(p["basis_set"], kinds, "basis_set")
    pots = per_element(p["potential"], kinds, "potential")
    for k in kinds:
        lines += [f"    &KIND {k}", f"      BASIS_SET {basis[k]}", f"      POTENTIAL {pots[k]}", "    &END KIND"]
    lines += ["  &END SUBSYS", "  &PRINT", "    &FORCES ON", "    &END FORCES", "  &END PRINT", "&END FORCE_EVAL"]
    return "\n".join(lines) + "\n"


def parse_cp2k(text: str, nat: int) -> dict:
    res = {"converged": "SCF run NOT converged" not in text and bool(re.search(r"SCF run converged in", text))}
    m = re.findall(r"ENERGY\|\s+Total FORCE_EVAL \( QS \) energy \[[^\]]+\]:?\s+(-?\d+\.\d+)", text)
    if m:
        res["energy_ha"] = float(m[-1])
    # Forces: the classic table ("ATOMIC FORCES in [a.u.]") or the FORCES| lines of newer releases.
    num = r"(-?\d+\.\d+(?:[eE][-+]?\d+)?)"
    forces = []
    if "ATOMIC FORCES in" in text:
        tail = text.rsplit("ATOMIC FORCES in", 1)[1]
        forces = re.findall(rf"^\s*\d+\s+\d+\s+\S+\s+{num}\s+{num}\s+{num}\s*$", tail, re.MULTILINE)[:nat]
    if len(forces) < nat:
        forces = re.findall(rf"^\s*FORCES\|\s+\d+\s+{num}\s+{num}\s+{num}", text, re.MULTILINE)[-nat:]
    if len(forces) == nat:
        res["forces_ev_a"] = [[float(x) * HA_BOHR_EV_A for x in f] for f in forces]
    grids = re.findall(r"count for grid\s+(\d+):\s+(\d+)\s+cutoff \[a\.u\.\]\s+([\d.]+)", text)
    if grids:
        n = len({int(g) for g, _, _ in grids})
        last = grids[-n:]
        res["grid_counts"] = [int(c) for _, c, _ in last]
        res["grid_cutoffs_ha"] = [float(cut) for _, _, cut in last]
    m = re.findall(r"SCF run converged in\s+(\d+)\s+steps", text)
    if m:
        res["scf_steps"] = sum(int(x) for x in m)
    m = re.search(r"Estimated peak process memory \[MiB\]\s+(\d+)", text)
    if m:
        res["peak_memory_mib"] = int(m.group(1))
    m = re.search(r"CP2K\|\s+version string:\s+(.+)", text)
    if m:
        res["cp2k_version"] = m.group(1).strip()
    return res


def run(a: argparse.Namespace) -> None:
    p = json.loads(Path(a.point).read_text())
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "cp2k.inp").write_text(cp2k_input(p))
    env = dict(os.environ)
    data = Path(sys.prefix) / "share" / "cp2k" / "data"
    if data.is_dir():
        env.setdefault("CP2K_DATA_DIR", str(data))
    np_ = max(1, a.np)
    cmd = ["mpiexec", "-n", str(np_), "cp2k.psmp", "-i", "cp2k.inp", "-o", "cp2k.out"]
    t0 = time.time()
    proc = subprocess.run(cmd, cwd=out, env=env, capture_output=True, text=True, check=False)
    elapsed = time.time() - t0
    (out / "stderr.txt").write_text(proc.stdout[-20000:] + proc.stderr[-20000:])
    for f in out.glob("point-RESTART.wfn*"):
        f.unlink()
    text = (out / "cp2k.out").read_text(errors="replace") if (out / "cp2k.out").exists() else ""
    res = parse_cp2k(text, len(p["symbols"]))
    keep = ("structure", "sweep", "cutoff", "rel_cutoff", "kmesh", "scf", "smearing", "ngrids")
    point = {k: p[k] for k in keep}
    point.update(natoms=len(p["symbols"]), mpi_ranks=np_, seconds=round(elapsed, 2), exit_code=proc.returncode, **res)
    (out / "point.json").write_text(json.dumps(point, indent=2))
    print(json.dumps({k: point.get(k) for k in ("structure", "sweep", "cutoff", "rel_cutoff", "energy_ha", "converged", "seconds")}))
    if proc.returncode != 0 or "energy_ha" not in res or not res["converged"]:
        # Keep going: the report lists failed points instead of losing the sweep.
        print(f"cp2k did not finish a converged SCF (exit {proc.returncode}); see cp2k.out", file=sys.stderr)


def complete(p: dict) -> bool:
    # A point without energy or forces cannot be compared: count it as failed, never as zero error.
    return bool(p.get("converged")) and "energy_ha" in p and "forces_ev_a" in p


def load_points(folder: str) -> list[dict]:
    return [json.loads(f.read_text()) for f in Path(folder).rglob("point.json")]


def missing(points: list[dict], name: str, sweep: str, key: str, expected: list[float]) -> list[float]:
    """Requested values of one sweep without a point.json: the map dropped them (walltime, memory or node loss)."""
    have = {p[key] for p in points if p["structure"] == name and p["sweep"] == sweep}
    return [v for v in expected if v not in have]


def compare(pts: list[dict], key: str) -> list[dict]:
    """Rows sorted by `key`, with errors against the densest finished point."""
    pts = sorted((p for p in pts if complete(p)), key=lambda p: p[key])
    if not pts:
        return []
    ref = pts[-1]
    rows = []
    for p in pts:
        counts = p.get("grid_counts") or []
        total = sum(counts) or 1
        rows.append(
            {
                "structure": p["structure"],
                "sweep": p["sweep"],
                "cutoff_ry": p["cutoff"],
                "rel_cutoff_ry": p["rel_cutoff"],
                "kmesh": "x".join(map(str, p["kmesh"])),
                "energy_ha": p["energy_ha"],
                "energy_err_mev_atom": abs(p["energy_ha"] - ref["energy_ha"]) * HA_EV * 1000 / p["natoms"],
                "force_err_mev_a": 1000 * max((math.dist(x, y) for x, y in zip(p["forces_ev_a"], ref["forces_ev_a"])), default=0.0),
                "max_force_ev_a": max(math.hypot(*f) for f in p["forces_ev_a"]),
                "grid_counts": " ".join(map(str, counts)),
                "finest_grid_share": round(counts[0] / total, 4) if counts else None,
                "scf_steps": p.get("scf_steps"),
                "peak_memory_mib": p.get("peak_memory_mib"),
                "seconds": p["seconds"],
                "mpi_ranks": p["mpi_ranks"],
            }
        )
    return rows


def choose(rows: list[dict], th: dict) -> tuple[dict, bool]:
    """Cheapest row from which every denser row is within both thresholds; the reference if none."""
    ok = [r["energy_err_mev_atom"] <= th["energy_mev_atom"] and r["force_err_mev_a"] <= th["force_mev_a"] for r in rows[:-1]]
    for i in range(len(ok)):
        if all(ok[i:]):
            return rows[i], True
    return rows[-1], False


def pick(a: argparse.Namespace) -> None:
    setup_info = json.loads(Path(a.setup).read_text())
    th = setup_info["thresholds"]
    points = load_points(a.cutoff_runs)
    out = Path(a.out_points)
    out.mkdir(parents=True, exist_ok=True)
    chosen = {}
    for name, info in setup_info["structures"].items():
        rows = compare([p for p in points if p["structure"] == name], "cutoff")
        if len(rows) < 2:
            print(f"{name}: fewer than two converged CUTOFF points; no REL_CUTOFF sweep", file=sys.stderr)
            chosen[name] = None
            continue
        best, within = choose(rows, th)
        # A reference below the densest requested value (that point dropped or failed) proves nothing about the top of the range.
        ref_ok = rows[-1]["cutoff_ry"] == max(setup_info["cutoffs"])
        chosen[name] = {"cutoff_ry": best["cutoff_ry"], "converged_within_range": within and ref_ok, "reference_cutoff_ry": rows[-1]["cutoff_ry"]}
        if not ref_ok:
            print(f"{name}: the densest CUTOFF {max(setup_info['cutoffs']):g} Ry has no converged point; reference is {rows[-1]['cutoff_ry']:g} Ry", file=sys.stderr)
        for rel in setup_info["rel_cutoffs"]:
            point = {**info["base"], "sweep": "rel_cutoff", "cutoff": best["cutoff_ry"], "rel_cutoff": rel}
            (out / f"{name}__rel_{rel:g}.json").write_text(json.dumps(point))
        print(f"{name}: CUTOFF {best['cutoff_ry']:g} Ry{'' if chosen[name]['converged_within_range'] else ' (not converged inside the range)'}")
    Path(a.out_pick).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out_pick).write_text(json.dumps(chosen, indent=2))


def report(a: argparse.Namespace) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    setup_info = json.loads(Path(a.setup).read_text())
    th = setup_info["thresholds"]
    cut_pick = json.loads(Path(a.pick).read_text())
    points = load_points(a.cutoff_runs) + load_points(a.rel_runs)
    if not points:
        sys.exit("no finished points")
    failed = [f"{p['structure']} CUTOFF={p['cutoff']:g} REL_CUTOFF={p['rel_cutoff']:g}: no converged SCF" for p in points if not complete(p)]
    names = list(setup_info["structures"])
    for name in names:
        for v in missing(points, name, "cutoff", "cutoff", setup_info["cutoffs"]):
            failed.append(f"{name} CUTOFF={v:g} REL_CUTOFF={setup_info['rel_cutoff_fixed']:g}: dropped (walltime or crash)")
        pk = cut_pick.get(name)
        if pk:
            for v in missing(points, name, "rel_cutoff", "rel_cutoff", setup_info["rel_cutoffs"]):
                failed.append(f"{name} CUTOFF={pk['cutoff_ry']:g} REL_CUTOFF={v:g}: dropped (walltime or crash)")
    failed.sort()
    rows_out, result = [], {}
    fig, axes = plt.subplots(len(names), 2, figsize=(10, 3.4 * len(names)), squeeze=False)
    for i, name in enumerate(names):
        info = setup_info["structures"][name]
        base = info["base"]
        result[name] = {
            "formula": info["formula"],
            "natoms": info["natoms"],
            "basis_set": base["basis_set"],
            "potential": base["potential"],
            "kmesh": "x".join(map(str, base["kmesh"])),
            "scf": base["scf"],
            "smearing": base["smearing"],
        }
        mine = [p for p in points if p["structure"] == name]
        if mine and all(complete(p) and max(math.hypot(*f) for f in p["forces_ev_a"]) < NO_FORCE_EV_A for p in mine):
            result[name]["warning"] = "all forces are below 1 meV/Å (zero by symmetry): the force threshold tests nothing; move one atom slightly and rerun"
        for j, (sweep, key) in enumerate((("cutoff", "cutoff"), ("rel_cutoff", "rel_cutoff"))):
            ax = axes[i][j]
            rows = compare([p for p in mine if p["sweep"] == sweep], key)
            if len(rows) < 2:
                result[name][sweep] = None
                ax.set_axis_off()
                continue
            best, within = choose(rows, th)
            top = max(setup_info["cutoffs"] if sweep == "cutoff" else setup_info["rel_cutoffs"])
            ref_missing = rows[-1][f"{key}_ry"] != top
            within = within and not ref_missing
            for r in rows:
                r["chosen"] = r is best
            rows_out += rows
            result[name][sweep] = {
                "cutoff_ry": best["cutoff_ry"],
                "rel_cutoff_ry": best["rel_cutoff_ry"],
                "energy_err_mev_atom": round(best["energy_err_mev_atom"], 4),
                "force_err_mev_a": round(best["force_err_mev_a"], 3),
                "grid_counts": best["grid_counts"],
                "converged_within_range": within,
                "reference": {"cutoff_ry": rows[-1]["cutoff_ry"], "rel_cutoff_ry": rows[-1]["rel_cutoff_ry"]},
                "densest_requested_missing": top if ref_missing else None,
            }
            x = [r[f"{key}_ry"] for r in rows[:-1]]
            ax.semilogy(x, [max(r["energy_err_mev_atom"], 1e-4) for r in rows[:-1]], "o-", color="#2b6cb0", label="|ΔE| meV/atom")
            ax.semilogy(x, [max(r["force_err_mev_a"], 1e-4) for r in rows[:-1]], "s--", color="#805ad5", label="max |ΔF| meV/Å")
            ax.axhline(th["energy_mev_atom"], color="#c53030", ls="--", lw=1, label=f"{th['energy_mev_atom']:g} meV/atom")
            ax.axhline(th["force_mev_a"], color="#c53030", ls=":", lw=1, label=f"{th['force_mev_a']:g} meV/Å")
            ax.axvline(best[f"{key}_ry"], color="#2f855a", lw=1, label="chosen")
            fixed = f"REL_CUTOFF {rows[0]['rel_cutoff_ry']:g}" if sweep == "cutoff" else f"CUTOFF {rows[0]['cutoff_ry']:g}"
            ax.set_xlabel(f"{key.upper()} (Ry), {fixed} Ry")
            ax.set_ylabel("error vs densest")
            label = name if name == info["formula"] else f"{name} ({info['formula']})"
            ax.set_title(f"{label}: {key.upper()}", fontsize=10)
            ax.legend(fontsize=7)
        rel = result[name].get("rel_cutoff")
        result[name]["recommended"] = (
            {"cutoff_ry": rel["cutoff_ry"], "rel_cutoff_ry": rel["rel_cutoff_ry"], "converged_within_range": rel["converged_within_range"] and bool((cut_pick.get(name) or {}).get("converged_within_range"))}
            if rel
            else None
        )
    fig.tight_layout()
    png = Path(a.out_png)
    png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png, dpi=110)

    if rows_out:
        with open(a.out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows_out[0]))
            w.writeheader()
            for r in rows_out:
                w.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in r.items()})
    else:
        Path(a.out_csv).write_text("")
    out = {
        "thresholds": th,
        "ngrids": setup_info["ngrids"],
        "xc": setup_info["xc"],
        "failed_points": failed,
        "rejected_structures": setup_info.get("rejected", {}),
        "structures": result,
    }
    Path(a.out_json).write_text(json.dumps(out, indent=2))

    def cell(v):
        return f"{v:.3f}" if isinstance(v, float) else ("" if v is None else str(v))

    html = [
        "<!doctype html><meta charset='utf-8'><title>CP2K cutoff convergence</title>",
        (
            "<style>body{font-family:system-ui,sans-serif;margin:2em;max-width:1150px}table{border-collapse:collapse;font-size:13px;margin:1em 0}"
            "td,th{border:1px solid #ccc;padding:3px 7px;text-align:right}tr.c{background:#e6ffed}th{background:#f4f4f4}</style>"
        ),
        "<h1>CP2K cutoff convergence</h1>",
        (
            f"<p>{setup_info['xc']}, NGRIDS {setup_info['ngrids']}. Thresholds against the densest setting of each sweep: "
            f"{th['energy_mev_atom']} meV/atom and {th['force_mev_a']} meV/Å. Grid counts: Gaussians mapped on each grid level, finest first.</p>"
        ),
    ]
    if failed:
        html.append("<p><b>Failed points (left out):</b> " + "; ".join(failed) + "</p>")
    if setup_info.get("rejected"):
        html.append("<p><b>Structures left out at setup:</b> " + "; ".join(setup_info["rejected"].values()) + "</p>")
    cols = ["sweep", "cutoff_ry", "rel_cutoff_ry", "energy_err_mev_atom", "force_err_mev_a", "max_force_ev_a", "grid_counts", "scf_steps", "peak_memory_mib", "seconds"]
    for name, r in result.items():
        html.append(f"<h2>{name} ({r['formula']}, {r['natoms']} atoms)</h2><ul>")
        names = ", ".join(f"{el}: {r['basis_set'][el]} / {r['potential'][el]}" for el in r["basis_set"])
        html.append(f"<li>{names}, k-mesh {r['kmesh']}, {'OT' if r['scf'] == 'ot' else 'diagonalization'}{', Fermi-Dirac smearing' if r['smearing'] else ''}</li>")
        rec = r.get("recommended")
        if rec:
            flag = "" if rec["converged_within_range"] else " <b>(not converged inside the range: extend the lists)</b>"
            html.append(f"<li>Recommended: <b>CUTOFF {rec['cutoff_ry']:g} Ry, REL_CUTOFF {rec['rel_cutoff_ry']:g} Ry</b>{flag}</li>")
        for sweep in ("cutoff", "rel_cutoff"):
            miss = (r.get(sweep) or {}).get("densest_requested_missing")
            if miss is not None:
                ref = r[sweep]["reference"][f"{sweep}_ry"]
                html.append(f"<li><b>The densest requested {sweep.upper()} ({miss:g} Ry) has no converged point; errors are against {ref:g} Ry instead.</b></li>")
        if r.get("warning"):
            html.append(f"<li><b>{r['warning']}</b></li>")
        else:
            html.append("<li><b>No recommendation: too few converged points.</b></li>")
        html.append("</ul><table><tr>" + "".join(f"<th>{c}</th>" for c in cols) + "</tr>")
        for row in (x for x in rows_out if x["structure"] == name):
            html.append(f"<tr class='{'c' if row['chosen'] else ''}'>" + "".join(f"<td>{cell(row[c])}</td>" for c in cols) + "</tr>")
        html.append("</table>")
    html.append(f"<img alt='convergence plots' style='max-width:100%' src='data:image/png;base64,{base64.b64encode(png.read_bytes()).decode()}'>")
    Path(a.out_html).write_text("\n".join(html))
    print(json.dumps(out, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("setup")
    s.add_argument("--structures", required=True)
    s.add_argument("--cutoffs", required=True)
    s.add_argument("--rel-cutoff", type=float, default=60.0)
    s.add_argument("--rel-cutoffs", required=True)
    s.add_argument("--ngrids", type=int, default=4)
    s.add_argument("--kspacing", type=float, default=0.3)
    s.add_argument("--smearing", choices=["on", "off"], default="off")
    s.add_argument("--electronic-temperature", type=float, default=300.0)
    s.add_argument("--basis-set", default="DZVP-MOLOPT-SR-GTH")
    s.add_argument("--potential", default="GTH-PBE")
    s.add_argument("--xc", default="PBE")
    s.add_argument("--e-tol", type=float, default=1.0)
    s.add_argument("--f-tol", type=float, default=5.0)
    s.add_argument("--out-points", required=True)
    s.add_argument("--out-setup", required=True)
    r = sub.add_parser("run")
    r.add_argument("--point", required=True)
    r.add_argument("--np", type=int, default=1)
    r.add_argument("--out", required=True)
    k = sub.add_parser("pick")
    k.add_argument("--setup", required=True)
    k.add_argument("--cutoff-runs", required=True)
    k.add_argument("--out-points", required=True)
    k.add_argument("--out-pick", required=True)
    p = sub.add_parser("report")
    p.add_argument("--setup", required=True)
    p.add_argument("--pick", required=True)
    p.add_argument("--cutoff-runs", required=True)
    p.add_argument("--rel-runs", required=True)
    p.add_argument("--out-csv", required=True)
    p.add_argument("--out-json", required=True)
    p.add_argument("--out-png", required=True)
    p.add_argument("--out-html", required=True)
    a = ap.parse_args()
    {"setup": setup, "run": run, "pick": pick, "report": report}[a.cmd](a)


if __name__ == "__main__":
    main()

"""CREST conformer ensembles: GFN-FF search, GFN2-xTB/ALPB reranking, Boltzmann weights.

    conformers.py stage   --molecules DIR --out DIR
    conformers.py search  --molecule FILE --solvent S --mode M --ewin W --max-rerank N
                          --temperature T --threads N --out DIR
    conformers.py summary --results DIR --solvent S --out-csv FILE --out-html FILE
    conformers.py selftest

Standard library only; needs `crest` (3.0.2) and `xtb` (6.8.0) on PATH for `search`.
Charge and unpaired electrons come from the XYZ comment line (`chrg=1 uhf=0`),
default 0 and 0.
"""

import argparse
import csv
import html
import json
import math
import os
import re
import resource
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HARTREE_KCAL = 627.509474
R_KCAL = 0.0019872043  # kcal/(mol K)
MODES = {"quick": ["--quick"], "squick": ["--squick"], "mquick": ["--mquick"], "full": []}
ELEMENTS = set(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
    "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm "
    "Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn".split()
)


# --- XYZ -------------------------------------------------------------------

def read_frames(path: Path) -> list[tuple[str, list[str]]]:
    """Return (comment, atom lines) per frame of a (multi-)XYZ file."""
    lines = path.read_text().splitlines()
    frames, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i].split()[0])
        frames.append((lines[i + 1] if i + 1 < len(lines) else "", lines[i + 2 : i + 2 + n]))
        i += n + 2
    return frames


def write_frames(path: Path, frames: list[tuple[str, list[str]]]) -> None:
    path.write_text("".join(f"{len(a)}\n{c}\n" + "\n".join(a) + "\n" for c, a in frames))


def parse_spin_charge(comment: str) -> tuple[int, int]:
    def key(name: str) -> int:
        m = re.search(rf"\b{name}\s*=\s*(-?\d+)", comment)
        return int(m.group(1)) if m else 0

    return key("chrg"), key("uhf")


def check_xyz(path: Path) -> tuple[int, int, int]:
    """Validate one single-structure XYZ; return (atoms, charge, uhf)."""
    try:
        frames = read_frames(path)
    except (ValueError, IndexError):
        raise SystemExit(f"{path.name}: not an XYZ file (first line must be the atom count)")
    if len(frames) != 1:
        raise SystemExit(f"{path.name}: expected one structure, found {len(frames)}")
    comment, atoms = frames[0]
    for line in atoms:
        parts = line.split()
        if len(parts) < 4 or parts[0].capitalize() not in ELEMENTS:
            raise SystemExit(f"{path.name}: bad atom line {line!r}")
        [float(x) for x in parts[1:4]]
    chrg, uhf = parse_spin_charge(comment)
    electrons = sum(ATOMIC_NUMBER[p.split()[0].capitalize()] for p in atoms) - chrg
    if (electrons - uhf) % 2:
        raise SystemExit(f"{path.name}: {electrons} electrons cannot have uhf={uhf}; fix chrg/uhf in the comment line")
    return len(atoms), chrg, uhf


ATOMIC_NUMBER = {s: i + 1 for i, s in enumerate(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
    "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm "
    "Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn".split())}


def boltzmann(energies_eh: list[float], temperature: float) -> list[float]:
    e0 = min(energies_eh)
    w = [math.exp(-(e - e0) * HARTREE_KCAL / (R_KCAL * temperature)) for e in energies_eh]
    return [x / sum(w) for x in w]


# --- stage -----------------------------------------------------------------

def stage(a: argparse.Namespace) -> None:
    files = sorted(p for p in a.molecules.iterdir() if p.suffix.lower() == ".xyz")
    if not files:
        raise SystemExit("no .xyz files in the molecules folder")
    # The map takes every file here as an item: drop files left by an earlier run.
    shutil.rmtree(a.out, ignore_errors=True)
    a.out.mkdir(parents=True)
    for p in files:
        n, chrg, uhf = check_xyz(p)
        shutil.copy(p, a.out / f"{re.sub(r'[^A-Za-z0-9_-]', '_', p.stem)}.xyz")
        print(f"{p.name}: {n} atoms, chrg={chrg}, uhf={uhf}")
    print(f"staged {len(files)} molecules")


# --- search ----------------------------------------------------------------

def run(cmd: list[str], cwd: Path, log: Path, env: dict | None = None) -> None:
    with log.open("w") as fh:
        rc = subprocess.run(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, env=env).returncode
    if rc != 0:
        tail = "\n".join(log.read_text(errors="replace").splitlines()[-30:])
        raise SystemExit(f"{' '.join(cmd)} failed (exit {rc}):\n{tail}")


def unlimit_stack() -> None:
    """Same as `ulimit -s unlimited` (or the hard limit) for every child process."""
    soft, hard = resource.getrlimit(resource.RLIMIT_STACK)
    resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))


def gfn2_opt(i: int, atoms: list[str], base: Path, flags: list[str]) -> dict:
    d = base / f"{i:03d}"
    d.mkdir(parents=True)  # own directory: no shared xtbrestart, .CHRG or .UHF files
    write_frames(d / "conf.xyz", [("", atoms)])
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    log = d / "xtb.out"
    with log.open("w") as fh:
        rc = subprocess.run(["xtb", "conf.xyz", "--gfn", "2", "--opt", *flags], cwd=d,
                            stdout=fh, stderr=subprocess.STDOUT, env=env).returncode
    text = log.read_text(errors="replace")
    ok = rc == 0 and "GEOMETRY OPTIMIZATION CONVERGED" in text and (d / "xtbopt.xyz").exists()
    if not ok:
        return {"index": i, "converged": False}
    comment, opt = read_frames(d / "xtbopt.xyz")[0]
    m = re.search(r"energy:\s*(-?\d+\.\d+)", comment)
    return {"index": i, "converged": True, "energy": float(m.group(1)), "atoms": opt}


def search(a: argparse.Namespace) -> None:
    t0 = time.time()
    unlimit_stack()
    name = a.molecule.stem
    n, chrg, uhf = check_xyz(a.molecule)
    a.out.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f"crest_{name}_", dir=a.out))
    shutil.copy(a.molecule, work / "input.xyz")
    solv = [] if a.solvent == "none" else ["--alpb", a.solvent]
    charge_flags = ["--chrg", str(chrg), "--uhf", str(uhf)]

    # 1. iMTD-GC conformer search at GFN-FF (CREST 3.0.2 refuses --gfn2//gfnff without --legacy).
    run(["crest", "input.xyz", "--gfnff", *MODES[a.mode], "--ewin", str(a.ewin), *solv,
         *charge_flags, "-T", str(a.threads)], work, a.out / "crest_gfnff.log")
    shutil.copy(work / "crest_conformers.xyz", a.out / "conformers_gfnff.xyz")
    ff = read_frames(work / "crest_conformers.xyz")
    ff_e = [float(c.split()[0]) for c, _ in ff]
    print(f"{name}: {len(ff)} GFN-FF conformers within {a.ewin} kcal/mol")

    # 2. GFN2-xTB (+ALPB) re-optimisation of the lowest GFN-FF conformers, one thread each.
    picked = ff[: a.max_rerank]
    with ThreadPoolExecutor(a.threads) as pool:
        res = list(pool.map(lambda x: gfn2_opt(x[0], x[1][1], work / "gfn2", solv + charge_flags),
                            enumerate(picked)))
    good = [r for r in res if r["converged"]]
    if not good:
        raise SystemExit(f"{name}: no GFN2-xTB optimisation converged; see {work}/gfn2/*/xtb.out")
    write_frames(work / "gfn2_all.xyz", [(f"  {r['energy']:.10f}  ff_rank={r['index'] + 1}", r["atoms"]) for r in good])

    # 3. CREGEN removes duplicates the re-optimisation merged, keeps the energy window, sorts.
    sort_dir = work / "cregen"
    sort_dir.mkdir()
    shutil.copy(work / "gfn2_all.xyz", sort_dir / "gfn2_all.xyz")
    best = min(good, key=lambda r: r["energy"])
    write_frames(sort_dir / "ref.xyz", [("", best["atoms"])])  # CREGEN needs a reference structure
    run(["crest", "ref.xyz", "--cregen", "gfn2_all.xyz", "--ewin", str(a.ewin), "--temp", str(a.temperature)],
        sort_dir, a.out / "cregen.log")
    uniq = read_frames(sort_dir / "crest_ensemble.xyz")
    energies = [float(c.split()[0]) for c, _ in uniq]
    weights = boltzmann(energies, a.temperature)
    by_energy = {round(r["energy"], 8): r["index"] + 1 for r in good}
    rows = []
    for (c, atoms), e, w in zip(uniq, energies, weights):
        rel = (e - energies[0]) * HARTREE_KCAL
        rows.append({"rank": len(rows) + 1, "energy_eh": e, "erel_kcal": round(rel, 3),
                     "weight": round(w, 4), "gfnff_rank": by_energy.get(round(e, 8))})
    write_frames(a.out / "conformers_gfn2.xyz",
                 [(f"  {r['energy_eh']:.10f}  erel_kcal={r['erel_kcal']:.3f} weight={r['weight']:.4f}", at)
                  for r, (_, at) in zip(rows, uniq)])
    write_frames(a.out / "lowest.xyz", [(f"  {energies[0]:.10f}  {name} GFN2-xTB lowest", uniq[0][1])])
    cum, n90 = 0.0, 0
    for r in rows:
        cum += r["weight"]
        n90 += 1
        if cum >= 0.9:
            break
    summary = {
        "molecule": name, "atoms": n, "chrg": chrg, "uhf": uhf, "solvent": a.solvent, "mode": a.mode,
        "ewin_kcal": a.ewin, "temperature_K": a.temperature,
        "gfnff_conformers": len(ff), "reranked": len(picked), "unconverged": len(picked) - len(good),
        "gfn2_conformers": len(rows), "lowest_energy_eh": energies[0], "lowest_weight": rows[0]["weight"],
        "conformers_for_90pct": n90, "lowest_gfnff_rank": rows[0]["gfnff_rank"],
        "gfnff_span_kcal": round((max(ff_e) - min(ff_e)) * HARTREE_KCAL, 3),
        "conformers": rows[:20], "wall_s": round(time.time() - t0, 1),
        "versions": {"crest": tool_version(["crest", "--version"], r"Version\s+(\S+)"),
                     "xtb": tool_version(["xtb", "--version"], r"xtb version\s+(\S+)")},
    }
    (a.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    shutil.rmtree(work)
    print(json.dumps({k: summary[k] for k in ("molecule", "gfnff_conformers", "gfn2_conformers",
                                               "lowest_weight", "lowest_gfnff_rank", "wall_s")}))


def tool_version(cmd: list[str], pattern: str) -> str | None:
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=60).stdout
    except (OSError, subprocess.TimeoutExpired):
        return None
    m = re.search(pattern, out)
    return m.group(1).rstrip(",") if m else None


# --- summary ---------------------------------------------------------------

COLUMNS = ["molecule", "atoms", "chrg", "uhf", "solvent", "gfnff_conformers", "reranked", "unconverged",
           "gfn2_conformers", "lowest_energy_eh", "lowest_weight", "conformers_for_90pct", "lowest_gfnff_rank"]


def summary(a: argparse.Namespace) -> None:
    recs = [json.loads(p.read_text()) for p in sorted(a.results.glob("*/summary.json"))]
    if not recs:
        raise SystemExit("no summary.json in the results folder")
    a.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with a.out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, COLUMNS)
        w.writeheader()
        for r in recs:
            w.writerow({k: r[k] for k in COLUMNS})
    a.out_html.write_text(report_html(recs, a.solvent))
    print(f"{len(recs)} molecules summarised")


def report_html(recs: list[dict], solvent: str) -> str:
    def table(head: list[str], rows: list[list]) -> str:
        th = "".join(f"<th>{html.escape(h)}</th>" for h in head)
        tr = "".join("<tr>" + "".join(f"<td>{html.escape(str(c))}</td>" for c in r) + "</tr>" for r in rows)
        return f"<table><tr>{th}</tr>{tr}</table>"

    v = recs[0].get("versions", {})
    parts = [
        "<!doctype html><meta charset=utf-8><title>CREST conformer ensembles</title>",
        "<style>body{font:14px system-ui;margin:2em;max-width:1100px}table{border-collapse:collapse;margin:1em 0}"
        "td,th{border:1px solid #ccc;padding:4px 8px;text-align:right}th{background:#f3f3f3}"
        "td:first-child{text-align:left}</style>",
        "<h1>CREST conformer ensembles</h1>",
        f"<p>GFN-FF iMTD-GC search (CREST {v.get('crest')}), GFN2-xTB re-optimisation (xtb {v.get('xtb')})"
        f", solvent: {html.escape('gas phase' if solvent == 'none' else 'ALPB ' + solvent)}, "
        f"Boltzmann weights at {recs[0]['temperature_K']} K.</p>",
        table(["Molecule", "Atoms", "Charge", "GFN-FF conformers", "GFN2 conformers", "Weight of lowest",
               "Conformers for 90%", "GFN-FF rank of GFN2 lowest"],
              [[r["molecule"], r["atoms"], r["chrg"], r["gfnff_conformers"], r["gfn2_conformers"],
                f"{r['lowest_weight']:.2f}", r["conformers_for_90pct"], r["lowest_gfnff_rank"]] for r in recs]),
    ]
    for r in recs:
        parts.append(f"<h2>{html.escape(r['molecule'])}</h2>")
        parts.append(table(["Rank", "E (Eh)", "ΔE (kcal/mol)", "Weight", "GFN-FF rank"],
                           [[c["rank"], f"{c['energy_eh']:.6f}", f"{c['erel_kcal']:.2f}", f"{c['weight']:.3f}",
                             c["gfnff_rank"]] for c in r["conformers"]]))
    return "\n".join(parts) + "\n"


# --- self-check ------------------------------------------------------------

def selftest() -> None:
    w = boltzmann([-10.0, -10.0, -10.0 + 1 / HARTREE_KCAL], 298.15)
    assert abs(w[0] - w[1]) < 1e-12 and abs(sum(w) - 1) < 1e-12 and 0.08 < w[2] / w[0] < 0.2, w
    assert parse_spin_charge("chrg=1 uhf=0 smiles=x") == (1, 0)
    assert parse_spin_charge("  -12.3") == (0, 0)
    with tempfile.TemporaryDirectory() as t:
        p = Path(t) / "h2o.xyz"
        p.write_text("3\nchrg=0\nO 0 0 0\nH 0 0 0.96\nH 0.93 0 -0.24\n")
        assert check_xyz(p) == (3, 0, 0)
        p.write_text("3\nchrg=1 uhf=0\nO 0 0 0\nH 0 0 0.96\nH 0.93 0 -0.24\n")
        try:
            check_xyz(p)
            raise AssertionError("odd electrons with uhf=0 accepted")
        except SystemExit:
            pass
    print("selftest ok")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("stage")
    s.add_argument("--molecules", type=Path, required=True)
    s.add_argument("--out", type=Path, required=True)
    s = sub.add_parser("search")
    s.add_argument("--molecule", type=Path, required=True)
    s.add_argument("--solvent", default="none")
    s.add_argument("--mode", choices=sorted(MODES), default="quick")
    s.add_argument("--ewin", type=float, default=6.0)
    s.add_argument("--max-rerank", type=int, default=20)
    s.add_argument("--temperature", type=float, default=298.15)
    s.add_argument("--threads", type=int, default=4)
    s.add_argument("--out", type=Path, required=True)
    s = sub.add_parser("summary")
    s.add_argument("--results", type=Path, required=True)
    s.add_argument("--solvent", default="none")
    s.add_argument("--out-csv", type=Path, required=True)
    s.add_argument("--out-html", type=Path, required=True)
    sub.add_parser("selftest")
    a = ap.parse_args()
    {"stage": stage, "search": search, "summary": summary, "selftest": lambda _: selftest()}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())

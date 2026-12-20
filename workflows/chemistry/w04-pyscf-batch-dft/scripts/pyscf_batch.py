"""PySCF Batch DFT: route -> [map] one DFT job per molecule (CPU or GPU) -> summary.

route    check every XYZ (charge, spin, electron parity), stage one file per molecule,
         write route.json with the device and the molecules that were rejected
dft      one density-fitted RKS/UKS single point per molecule with PySCF 2.15.1,
         or GPU4PySCF 1.9.4 when the device is gpu; DIIS first, second-order SCF if
         DIIS does not converge; energy, HOMO-LUMO gap, dipole, cycles and timings
summary  one row per molecule, failed molecules listed with their reason
"""

import argparse
import csv
import html
import json
import os
import re
import resource
import shutil
import time
import traceback
from pathlib import Path

HARTREE_EV = 27.211386245988
ELEMENTS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split()
Z = {s: i + 1 for i, s in enumerate(ELEMENTS)}


def comment_int(comment: str, key: str, pattern: str) -> int:
    """`key=<int>` from the comment line; 0 when absent, an error when it does not parse."""
    if not re.search(rf"\b{key}\s*=", comment, re.I):
        return 0
    m = re.search(rf"\b{key}\s*=\s*({pattern})(?![\w.])", comment, re.I)
    if not m:
        raise ValueError(f"cannot read {key} in the comment line {comment!r}; write {key}=<integer>")
    return int(m.group(1))


def sidecar_int(meta: dict, key: str, default: int, pattern: str) -> int:
    """An integer from the JSON sidecar (a number or a string like "+1"); an error otherwise."""
    v = meta.get(key, default)
    if isinstance(v, bool) or not re.fullmatch(pattern, str(v).strip()):
        raise ValueError(f"cannot read {key}={v!r} in the JSON sidecar; use an integer")
    return int(v)


def read_xyz(path: Path) -> tuple[int, int, list[tuple[str, float, float, float]], str]:
    """Atoms, charge and spin (2S) of one XYZ file; a <stem>.json sidecar overrides the comment."""
    lines = path.read_text().splitlines()
    n = int(lines[0].split()[0])
    comment = lines[1] if len(lines) > 1 else ""
    atoms = []
    for line in lines[2 : 2 + n]:
        sym, x, y, z = line.split()[:4]
        sym = sym.capitalize()
        if sym not in Z:
            raise ValueError(f"unknown element {sym!r}")
        atoms.append((sym, float(x), float(y), float(z)))
    if len(atoms) != n:
        raise ValueError(f"header says {n} atoms, found {len(atoms)}")
    charge = comment_int(comment, "charge", r"[+-]?\d+")
    spin = comment_int(comment, "spin", r"\+?\d+")
    sidecar = path.with_suffix(".json")
    if sidecar.exists():
        meta = json.loads(sidecar.read_text())
        charge = sidecar_int(meta, "charge", charge, r"[+-]?\d+")
        spin = sidecar_int(meta, "spin", spin, r"\+?\d+")
    nelec = sum(Z[a[0]] for a in atoms) - charge
    if nelec <= 0 or spin > nelec or (nelec - spin) % 2:
        raise ValueError(
            f"{nelec} electrons cannot have spin={spin} (spin is 2S = N_alpha - N_beta)"
        )
    return charge, spin, atoms, comment


# --- route -----------------------------------------------------------------


def route(a: argparse.Namespace) -> None:
    files = sorted(p for p in a.molecules.iterdir() if p.suffix.lower() == ".xyz")
    if not files:
        raise SystemExit("no .xyz files in the molecules folder")
    # The map takes every file here as an item: drop files left by an earlier run.
    shutil.rmtree(a.out, ignore_errors=True)
    a.out.mkdir(parents=True)
    staged, rejected = [], []
    for p in files:
        name = re.sub(r"[^A-Za-z0-9_-]", "_", p.stem)
        try:
            charge, spin, atoms, _ = read_xyz(p)
        except Exception as exc:  # a bad file is listed, not fatal
            rejected.append({"molecule": name, "reason": f"input: {exc}"})
            print(f"{p.name}: rejected ({exc})")
            continue
        body = "\n".join(f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, x, y, z in atoms)
        (a.out / f"{name}.xyz").write_text(
            f"{len(atoms)}\ncharge={charge} spin={spin}\n{body}\n"
        )
        staged.append(name)
        print(f"{p.name}: {len(atoms)} atoms, charge={charge}, spin={spin}")
    if not staged:
        raise SystemExit("no valid molecules")
    a.route.parent.mkdir(parents=True, exist_ok=True)
    a.route.write_text(
        json.dumps({"device": a.device, "molecules": staged, "rejected": rejected}, indent=1)
    )
    print(f"staged {len(staged)} molecules for {a.device}, rejected {len(rejected)}")


# --- dft -------------------------------------------------------------------


def as_numpy(x):
    return x.get() if hasattr(x, "get") and not isinstance(x, dict) else x


def frontier(mo_energy, mo_occ) -> tuple[float, float]:
    """HOMO and LUMO in Hartree over both spins for UKS."""
    import numpy as np

    e, occ = np.asarray(as_numpy(mo_energy)), np.asarray(as_numpy(mo_occ))
    return float(e[occ > 0].max()), float(e[occ == 0].min())


def dft(a: argparse.Namespace) -> None:
    t_start = time.perf_counter()
    name = a.molecule.stem
    out = a.out
    out.mkdir(parents=True, exist_ok=True)
    charge, spin, atoms, _ = read_xyz(a.molecule)

    from pyscf import gto, lib

    lib.num_threads(a.threads)
    # def2 basis sets need their ECPs set explicitly for elements beyond Kr.
    heavy = any(Z[s] > 36 for s, *_ in atoms)
    ecp = a.basis if heavy and a.basis.lower().startswith("def2") else None
    mol = gto.M(
        atom=[(s, (x, y, z)) for s, x, y, z in atoms],
        basis=a.basis,
        ecp=ecp,
        charge=charge,
        spin=spin,
        unit="Angstrom",
        max_memory=a.memory_mb,
        verbose=4,
        output=str(out / "pyscf.log"),
        dump_input=False,
    )
    mf = mol.UKS(xc=a.xc) if spin else mol.RKS(xc=a.xc)
    mf.grids.level = a.grid_level
    mf.max_cycle = 100
    mf = mf.density_fit()
    if a.device == "gpu":
        mf = mf.to_gpu()

    t_scf = time.perf_counter()
    mf.kernel()
    cycles = int(getattr(mf, "cycles", 0) or 0)
    solver = "DIIS"
    if not mf.converged:
        # Second-order SCF from the DIIS orbitals.
        mf = mf.newton()
        mf.kernel(mf.mo_coeff, mf.mo_occ)
        cycles += int(getattr(mf, "cycles", 0) or 0)
        solver = "DIIS then Newton"
    scf_s = time.perf_counter() - t_scf

    homo, lumo = frontier(mf.mo_energy, mf.mo_occ)
    # An ion's dipole depends on the origin, so it is left out for charge != 0.
    dip = None if charge else [float(v) for v in as_numpy(mf.dip_moment(unit="Debye", verbose=0))]
    result = {
        "molecule": name,
        "atoms": len(atoms),
        "charge": charge,
        "spin": spin,
        "method": ("UKS" if spin else "RKS") + f"/{a.xc}",
        "basis": a.basis,
        "nao": int(mol.nao),
        "device": a.device,
        "energy_Eh": float(mf.e_tot),
        "homo_eV": homo * HARTREE_EV,
        "lumo_eV": lumo * HARTREE_EV,
        "gap_eV": (lumo - homo) * HARTREE_EV,
        "dipole_D": sum(v * v for v in dip) ** 0.5 if dip else "",
        "dipole_xyz_D": dip,
        "scf_cycles": cycles,
        "solver": solver,
        "converged": bool(mf.converged),
        "scf_s": round(scf_s, 2),
        "wall_s": round(time.perf_counter() - t_start, 2),
        "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024),
    }
    if a.device == "gpu":
        import cupy

        # The CuPy pool keeps freed blocks, so its size at the end is its high-water mark.
        result["gpu_pool_mb"] = round(cupy.get_default_memory_pool().total_bytes() / 2**20)
        result["gpu_name"] = cupy.cuda.runtime.getDeviceProperties(0)["name"].decode()
    if spin:
        s2, _ = mf.spin_square()
        result["s2"] = float(as_numpy(s2))
    (out / "result.json").write_text(json.dumps(result, indent=1))
    print(json.dumps(result))
    if not mf.converged:
        raise SystemExit(f"{name}: SCF did not converge after {cycles} cycles")


# --- summary ---------------------------------------------------------------

COLUMNS = [
    "molecule", "atoms", "charge", "spin", "method", "basis", "nao", "device",
    "energy_Eh", "homo_eV", "lumo_eV", "gap_eV", "dipole_D", "s2",
    "scf_cycles", "solver", "converged", "scf_s", "wall_s", "peak_rss_mb", "gpu_pool_mb", "status",
]


def summary(a: argparse.Namespace) -> None:
    info = json.loads(a.route.read_text())
    rows = []
    for name in info["molecules"]:
        res = a.results / name / "result.json"
        if res.exists():
            row = json.loads(res.read_text())
            row["status"] = "ok"
        else:
            # The map dropped this molecule: its clone failed.
            row = {"molecule": name, "status": "failed: SCF or setup error, see the run log"}
        rows.append(row)
    for bad in info["rejected"]:
        rows.append({"molecule": bad["molecule"], "status": f"failed: {bad['reason']}"})

    def fmt(v):
        return f"{v:.8f}" if isinstance(v, float) and abs(v) > 50 else (
            f"{v:.4f}" if isinstance(v, float) else v
        )

    a.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with a.out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(r.get(k, "")) for k in COLUMNS})

    ok = [r for r in rows if r["status"] == "ok"]
    failed = [r for r in rows if r["status"] != "ok"]
    head = "".join(f"<th>{c}</th>" for c in COLUMNS)
    body = "".join(
        "<tr>" + "".join(f"<td>{html.escape(str(fmt(r.get(c, ''))))}</td>" for c in COLUMNS) + "</tr>"
        for r in rows
    )
    total = sum(r.get("wall_s", 0) for r in ok)
    a.out_html.write_text(
        "<!doctype html><meta charset='utf-8'><title>PySCF Batch DFT</title>"
        "<style>body{font-family:sans-serif;margin:2em}table{border-collapse:collapse}"
        "td,th{border:1px solid #ccc;padding:4px 8px;font-size:13px}</style>"
        f"<h1>PySCF Batch DFT</h1><p>{len(ok)} of {len(rows)} molecules done on "
        f"{html.escape(info['device'])}, {total:.1f} s of compute.</p>"
        + (
            "<p>Failed: " + ", ".join(html.escape(r["molecule"]) for r in failed) + "</p>"
            if failed
            else ""
        )
        + f"<table><tr>{head}</tr>{body}</table>"
    )
    print(f"{len(ok)} ok, {len(failed)} failed: {[r['molecule'] for r in failed]}")


def main() -> None:
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("route")
    r.add_argument("--molecules", type=Path, required=True)
    r.add_argument("--device", choices=["cpu", "gpu"], required=True)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--route", type=Path, required=True)
    d = sub.add_parser("dft")
    d.add_argument("--molecule", type=Path, required=True)
    d.add_argument("--xc", required=True)
    d.add_argument("--basis", required=True)
    d.add_argument("--grid-level", type=int, default=3)
    d.add_argument("--device", choices=["cpu", "gpu"], required=True)
    d.add_argument("--threads", type=int, default=int(os.environ.get("OMP_NUM_THREADS", "1")))
    d.add_argument("--memory-mb", type=int, default=4000)
    d.add_argument("--out", type=Path, required=True)
    s = sub.add_parser("summary")
    s.add_argument("--results", type=Path, required=True)
    s.add_argument("--route", type=Path, required=True)
    s.add_argument("--out-csv", type=Path, required=True)
    s.add_argument("--out-html", type=Path, required=True)
    a = p.parse_args()
    try:
        {"route": route, "dft": dft, "summary": summary}[a.cmd](a)
    except SystemExit:
        raise
    except Exception:
        traceback.print_exc()
        raise SystemExit(1)


if __name__ == "__main__":
    main()

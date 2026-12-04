"""W-60 steps: relax, volumes, fixed-volume relax, EOS fit.

Each step calls one atomate2 0.1.8 job in-process through `.original`, as
`ForceFieldEosMaker` (forcefields/flows/eos.py) chains them. Structures move
between tasks as pymatgen JSON.

Usage:
    eos.py relax --structure Si.cif --ff MACE-MP-0 --out relaxed.json --out-energy initial_relax.json
    eos.py volumes --structure relaxed.json --strain-min -0.05 --strain-max 0.05 --frames 6 --out volumes/
    eos.py fixed --structure volumes/v00.json --ff MACE-MP-0 --out eos_relax/v00/
    eos.py fit --relaxes eos_relax/ --initial initial_relax.json --out-points eos_points.csv \
        --out-curve eos_curve.csv --out-fits eos_fits.csv --out-json eos.json
    eos.py --selftest
"""

import argparse
import csv
import json
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np
from monty.serialization import dumpfn, loadfn
from pymatgen.core import Lattice, Structure

warnings.filterwarnings("ignore", category=UserWarning)

MODELS = ("murnaghan", "birch", "birch_murnaghan", "pourier_tarantola", "vinet")


def relax(a: argparse.Namespace) -> None:
    """Initial full relax: ForceFieldEosMaker's initial_relax_maker."""
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker

    maker = ForceFieldRelaxMaker(force_field_name=a.ff)
    doc = maker.make.original(maker, Structure.from_file(a.structure))
    s = doc.output.structure
    a.out.parent.mkdir(parents=True, exist_ok=True)
    s.to(filename=str(a.out))
    dumpfn({"E0": doc.output.energy, "V0": s.volume, "formula": s.composition.reduced_formula,
            "nsites": len(s), "force_field": a.ff}, a.out_energy)
    print(f"relaxed {s.formula} V={s.volume:.4f} A3 E={doc.output.energy:.6f} eV")


def strains(lo: float, hi: float, n: int) -> np.ndarray:
    """Linear strains as in CommonEosMaker.make, nudging an exact 0 off the relaxed point."""
    strain_l, strain_delta = np.linspace(lo, hi, n, retstep=True)
    zero = np.abs(strain_l) < 1e-15
    if np.any(zero):
        nzs = len(strain_l[zero])
        strain_l[zero] += strain_delta / (nzs + 1.0) * np.linspace(-1.0, 1.0, nzs)
    return strain_l


def volumes(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.eos import apply_strain_to_structure

    if not a.strain_min < a.strain_max:
        raise SystemExit(f"strain_min ({a.strain_min}) must be below strain_max ({a.strain_max})")
    if a.frames < 4:
        raise SystemExit("the EOS fit needs at least 4 frames")
    eps = strains(a.strain_min, a.strain_max, a.frames)
    ts = apply_strain_to_structure.original(
        Structure.from_file(a.structure), [(np.identity(3) * (1.0 + e)).tolist() for e in eps])
    a.out.mkdir(parents=True, exist_ok=True)
    for i, t in enumerate(ts):
        # Map slot names stop at the first dot, so no dots in the name.
        t.final_structure.to(filename=str(a.out / f"v{i:02d}.json"))
    print(f"wrote {len(ts)} volumes, linear strains {np.round(eps, 4).tolist()}")


def fixed(a: argparse.Namespace) -> None:
    """Fixed-volume relax of one strained cell: ForceFieldEosMaker's eos_relax_maker."""
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker

    maker = ForceFieldRelaxMaker(force_field_name=a.ff, relax_cell=False)
    doc = maker.make.original(maker, Structure.from_file(a.structure))
    s = doc.output.structure
    a.out.mkdir(parents=True, exist_ok=True)
    # dumpfn handles numpy/float32 values that json.dumps rejects.
    dumpfn({"volume": s.volume, "energy": doc.output.energy, "stress": doc.output.stress,
            "structure": s}, a.out / "relax.json")
    print(f"fixed-volume relax V={s.volume:.4f} A3 E={doc.output.energy:.6f} eV")


def fit(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.eos import PostProcessEosEnergy
    from pymatgen.analysis.eos import EOS

    rows = sorted((loadfn(p) for p in a.relaxes.glob("*/relax.json")), key=lambda r: r["volume"])
    init = loadfn(a.initial)
    vols = [float(r["volume"]) for r in rows]
    ens = [float(r["energy"]) for r in rows]
    pp = PostProcessEosEnergy()
    pp.fit({"relax": {"energy": ens, "volume": vols},
            "initial_relax": {"E0": init["E0"], "V0": init["V0"]}})
    res = pp.results["relax"]["EOS"]
    bm = res["birch_murnaghan"]
    if "exception" in bm:
        raise SystemExit(f"Birch-Murnaghan fit failed: {bm['exception']}")
    nat = init["nsites"]
    curve = EOS(eos_name="birch_murnaghan").fit(vols, ens)

    for p in (a.out_points, a.out_curve, a.out_fits, a.out_json):
        p.parent.mkdir(parents=True, exist_ok=True)
    with a.out_points.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["volume_A3", "linear_strain", "energy_eV", "energy_per_atom_eV", "bm_residual_meV_per_atom"])
        for v, e in zip(vols, ens, strict=True):
            w.writerow([round(v, 4), round((v / init["V0"]) ** (1 / 3) - 1, 5), round(e, 6),
                        round(e / nat, 6), round((e - float(curve.func(v))) / nat * 1000, 4)])
    grid = np.linspace(min(vols), max(vols), 61)
    with a.out_curve.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["volume_A3", "birch_murnaghan_eV"])
        w.writerows([round(float(v), 4), round(float(curve.func(v)), 6)] for v in grid)
    fits = {}
    with a.out_fits.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["model", "V0_A3", "E0_eV", "B0_GPa", "B1"])
        for m in MODELS:
            r = res.get(m, {})
            if "exception" in r or not r:
                w.writerow([m, "", "", "", ""])
                continue
            fits[m] = {"V0_A3": float(r["v0"]), "E0_eV": float(r["e0"]),
                       "B0_GPa": float(r["b0 GPa"]), "B1": float(r["b1"])}
            w.writerow([m, *(round(x, 4) for x in fits[m].values())])
    summary = {
        "formula": init["formula"], "nsites": nat, "force_field": init.get("force_field"),
        "n_points": len(rows), "relaxed_V0_A3": init["V0"], "relaxed_E0_eV": init["E0"],
        "V0_A3": fits["birch_murnaghan"]["V0_A3"], "V0_per_atom_A3": fits["birch_murnaghan"]["V0_A3"] / nat,
        "E0_eV": fits["birch_murnaghan"]["E0_eV"], "B0_GPa": fits["birch_murnaghan"]["B0_GPa"],
        "B1": fits["birch_murnaghan"]["B1"], "models": fits,
    }
    a.out_json.write_text(json.dumps(summary, indent=2))
    print(json.dumps({k: v for k, v in summary.items() if k != "models"}))


def selftest() -> None:
    """Volumes and fit on a synthetic Birch-Murnaghan curve; no force field needed."""
    odd = strains(-0.05, 0.05, 5)
    assert np.all(np.abs(odd) > 1e-3), odd  # exact 0 nudged off the relaxed point
    assert np.allclose(strains(-0.05, 0.05, 6), np.linspace(-0.05, 0.05, 6))
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        Structure(Lattice.cubic(3.0), ["Si"], [[0, 0, 0]]).to(filename=str(d / "s.json"))
        volumes(argparse.Namespace(structure=d / "s.json", strain_min=-0.05, strain_max=0.05,
                                   frames=6, out=d / "volumes"))
        vols = [Structure.from_file(p).volume for p in sorted((d / "volumes").glob("*.json"))]
        assert len(vols) == 6 and np.isclose(vols[0], 27 * 0.95**3) and np.isclose(vols[-1], 27 * 1.05**3), vols
        for i, v in enumerate(vols):
            slot = d / "eos_relax" / f"v{i:02d}"
            slot.mkdir(parents=True)
            # E(V) for V0=27, B0=0.6 eV/A3 (~96 GPa), B'=4, E0=-5.
            eta = (27 / v) ** (2 / 3)
            e = -5 + 9 * 27 * 0.6 / 16 * ((eta - 1) ** 3 * 4 + (eta - 1) ** 2 * (6 - 4 * eta))
            dumpfn({"volume": v, "energy": e}, slot / "relax.json")
        dumpfn({"E0": -5.0, "V0": 27.0, "formula": "Si", "nsites": 1, "force_field": "test"}, d / "init.json")
        fit(argparse.Namespace(relaxes=d / "eos_relax", initial=d / "init.json", out_points=d / "p.csv",
                               out_curve=d / "c.csv", out_fits=d / "f.csv", out_json=d / "eos.json"))
        res = json.loads((d / "eos.json").read_text())
        assert abs(res["V0_A3"] - 27) < 0.05 and abs(res["B0_GPa"] - 96.1) < 1 and abs(res["B1"] - 4) < 0.1, res
        assert res["n_points"] == 6 and set(res["models"]) == set(MODELS), res
        pts = list(csv.DictReader((d / "p.csv").open()))
        assert len(pts) == 6 and max(abs(float(r["bm_residual_meV_per_atom"])) for r in pts) < 0.01, pts
        assert abs(float(pts[0]["linear_strain"]) + 0.05) < 1e-4, pts[0]
        assert len((d / "c.csv").read_text().splitlines()) == 62
    print("eos.py selftest: OK")


def main() -> None:
    if "--selftest" in sys.argv:
        selftest()
        return
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("relax")
    r.add_argument("--structure", type=Path, required=True)
    r.add_argument("--ff", required=True)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--out-energy", type=Path, required=True)
    v = sub.add_parser("volumes")
    v.add_argument("--structure", type=Path, required=True)
    v.add_argument("--strain-min", type=float, default=-0.05)
    v.add_argument("--strain-max", type=float, default=0.05)
    v.add_argument("--frames", type=lambda x: int(float(x)), default=6)  # number params may arrive as "6.0"
    v.add_argument("--out", type=Path, required=True)
    x = sub.add_parser("fixed")
    x.add_argument("--structure", type=Path, required=True)
    x.add_argument("--ff", required=True)
    x.add_argument("--out", type=Path, required=True)
    f = sub.add_parser("fit")
    f.add_argument("--relaxes", type=Path, required=True)
    f.add_argument("--initial", type=Path, required=True)
    f.add_argument("--out-points", type=Path, required=True)
    f.add_argument("--out-curve", type=Path, required=True)
    f.add_argument("--out-fits", type=Path, required=True)
    f.add_argument("--out-json", type=Path, required=True)
    a = p.parse_args()
    {"relax": relax, "volumes": volumes, "fixed": fixed, "fit": fit}[a.cmd](a)


if __name__ == "__main__":
    main()

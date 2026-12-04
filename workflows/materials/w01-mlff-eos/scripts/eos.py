"""W-60 steps: relax, volumes, fixed-volume relax, EOS fit.

Each step calls one atomate2 0.1.8 job in-process through `.original`, as
`ForceFieldEosMaker` (forcefields/flows/eos.py) chains them. Structures move
between tasks as pymatgen JSON.

Usage:
    eos.py relax --structure Si.cif --ff MACE-MP-0 --out relaxed.json --out-energy initial_relax.json
    eos.py volumes --structure relaxed.json --max-strain 0.05 --frames 6 --out volumes/
    eos.py fixed --structure volumes/v00.json --ff MACE-MP-0 --out eos_relax/v00/
    eos.py fit --relaxes eos_relax/ --initial initial_relax.json --out-points eos_points.csv \
        --out-curve eos_curve.csv --out-fits eos_fits.csv --out-json eos.json
    eos.py --selftest
"""

import argparse
import csv
import json
import shutil
import sys
import tempfile
import warnings
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from monty.serialization import dumpfn, loadfn
from pymatgen.core import Lattice, Structure

warnings.filterwarnings("ignore", category=UserWarning)

MODELS = ("murnaghan", "birch", "birch_murnaghan", "pourier_tarantola", "vinet")


def read_structure(path: Path) -> Structure:
    """Entry read: a hosted upload keeps the declared name (Si.cif) whatever its content."""
    try:
        return Structure.from_file(path)
    except Exception:
        text = Path(path).read_text()
        for fmt in ("json", "poscar", "cif"):
            try:
                return Structure.from_str(text, fmt=fmt)
            except Exception:
                pass
    raise SystemExit(f"{path}: not a CIF, POSCAR or pymatgen JSON structure")


def converged(doc, maker):
    """ForceFieldRelaxMaker returns normally when it runs out of steps; stop instead."""
    if not doc.is_force_converged:
        raise SystemExit(f"relax did not reach fmax={maker.relax_kwargs.get('fmax', 0.1)} in {maker.steps} steps")
    return doc


def relax(a: argparse.Namespace) -> None:
    """Initial full relax: ForceFieldEosMaker's initial_relax_maker."""
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker

    maker = ForceFieldRelaxMaker(force_field_name=a.ff)
    doc = converged(maker.make.original(maker, read_structure(a.structure)), maker)
    s = doc.output.structure
    a.out.parent.mkdir(parents=True, exist_ok=True)
    s.to(filename=str(a.out))
    dumpfn({"E0": doc.output.energy, "V0": s.volume, "formula": s.composition.reduced_formula,
            "nsites": len(s), "force_field": a.ff}, a.out_energy)
    print(f"relaxed {s.formula} V={s.volume:.4f} A3 E={doc.output.energy:.6f} eV")


def strains(max_strain: float, n: int) -> np.ndarray:
    """Linear strains as in CommonEosMaker.make, nudging an exact 0 off the relaxed point."""
    strain_l, strain_delta = np.linspace(-max_strain, max_strain, n, retstep=True)
    zero = np.abs(strain_l) < 1e-15
    if np.any(zero):
        nzs = len(strain_l[zero])
        strain_l[zero] += strain_delta / (nzs + 1.0) * np.linspace(-1.0, 1.0, nzs)
    return strain_l


def volumes(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.eos import apply_strain_to_structure

    if not a.max_strain > 0:
        raise SystemExit(f"max_strain ({a.max_strain}) must be positive")
    if a.frames < 4:
        raise SystemExit("the EOS fit needs at least 4 frames")
    eps = strains(a.max_strain, a.frames)
    ts = apply_strain_to_structure.original(
        Structure.from_file(a.structure), [(np.identity(3) * (1.0 + e)).tolist() for e in eps])
    # The map takes every file here as an item: drop files left by an earlier run.
    shutil.rmtree(a.out, ignore_errors=True)
    a.out.mkdir(parents=True)
    for i, t in enumerate(ts):
        # Map slot names stop at the first dot, so no dots in the name.
        t.final_structure.to(filename=str(a.out / f"v{i:02d}.json"))
    print(f"wrote {len(ts)} volumes, linear strains {np.round(eps, 4).tolist()}")


def fixed(a: argparse.Namespace) -> None:
    """Fixed-volume relax of one strained cell: ForceFieldEosMaker's eos_relax_maker."""
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker

    maker = ForceFieldRelaxMaker(force_field_name=a.ff, relax_cell=False)
    doc = converged(maker.make.original(maker, Structure.from_file(a.structure)), maker)
    s = doc.output.structure
    a.out.mkdir(parents=True, exist_ok=True)
    # dumpfn handles numpy/float32 values that json.dumps rejects.
    dumpfn({"volume": s.volume, "energy": doc.output.energy, "stress": doc.output.stress,
            "structure": s}, a.out / "relax.json")
    print(f"fixed-volume relax V={s.volume:.4f} A3 E={doc.output.energy:.6f} eV")


def fit(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.eos import PostProcessEosEnergy
    from pymatgen.analysis.eos import EOS

    init = loadfn(a.initial)
    # CommonEosMaker fits the relaxed cell too (it is the first entry of jobs["relax"]).
    rows = [{"volume": init["V0"], "energy": init["E0"]}, *(loadfn(p) for p in a.relaxes.glob("*/relax.json"))]
    rows.sort(key=lambda r: r["volume"])
    vols = [float(r["volume"]) for r in rows]
    ens = [float(r["energy"]) for r in rows]
    pp = PostProcessEosEnergy()
    pp.fit({"relax": {"energy": ens, "volume": vols}})
    res = pp.results["relax"]["EOS"]
    check_fit(res["birch_murnaghan"], vols)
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
        "n_points": len(vols), "relaxed_V0_A3": init["V0"], "relaxed_E0_eV": init["E0"],
        "V0_A3": fits["birch_murnaghan"]["V0_A3"], "V0_per_atom_A3": fits["birch_murnaghan"]["V0_A3"] / nat,
        "E0_eV": fits["birch_murnaghan"]["E0_eV"], "B0_GPa": fits["birch_murnaghan"]["B0_GPa"],
        "B1": fits["birch_murnaghan"]["B1"], "models": fits,
    }
    a.out_json.write_text(json.dumps(summary, indent=2))
    print(json.dumps({k: v for k, v in summary.items() if k != "models"}))


def check_fit(bm: dict, vols: list[float]) -> None:
    """Stop on a failed, non-finite or out-of-range Birch-Murnaghan fit."""
    if "exception" in bm:
        raise SystemExit(f"Birch-Murnaghan fit failed: {bm['exception']}")
    vals = [float(bm[k]) for k in ("v0", "e0", "b0 GPa", "b1")]
    if not (np.all(np.isfinite(vals)) and bm["b0 GPa"] > 0 and min(vols) <= bm["v0"] <= max(vols)):
        raise SystemExit(f"Birch-Murnaghan fit is not physical (V0 {bm['v0']:.4g}, B0 {bm['b0 GPa']:.4g} GPa, "
                         f"volumes {min(vols):.4g} to {max(vols):.4g}); widen or recenter the strains")


def selftest() -> None:
    """Volumes and fit on a synthetic Birch-Murnaghan curve; no force field needed."""
    cu = Structure([[3.6, 0, 0], [0, 3.6, 0], [0, 0, 3.6]], ["Cu"], [[0, 0, 0]])
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "Si.cif"
        for text in (cu.to(fmt="poscar"), cu.to_json()):
            f.write_text(text)
            assert read_structure(f) == cu, text[:40]
        f.write_text("not a structure")
        try:
            read_structure(f)
            raise AssertionError("garbage read as a structure")
        except SystemExit:
            pass
    odd = strains(0.05, 5)
    assert np.all(np.abs(odd) > 1e-3), odd  # exact 0 nudged off the relaxed point
    assert np.allclose(strains(0.05, 6), np.linspace(-0.05, 0.05, 6))
    fake = lambda ok: SimpleNamespace(is_force_converged=ok)  # noqa: E731
    maker = SimpleNamespace(relax_kwargs={}, steps=500)
    assert converged(fake(True), maker)
    for bad in ({"v0": 30.0, "e0": -5, "b0 GPa": 90, "b1": 4}, {"v0": 27.0, "e0": -5, "b0 GPa": -1, "b1": 4},
                {"v0": float("nan"), "e0": -5, "b0 GPa": 90, "b1": 4}):
        try:
            check_fit(bad, [25.0, 29.0])
            raise AssertionError(f"check_fit accepted {bad}")
        except SystemExit:
            pass
    try:
        converged(fake(False), maker)
        raise AssertionError("unconverged relax accepted")
    except SystemExit as e:
        assert "fmax=0.1 in 500 steps" in str(e), e
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        Structure(Lattice.cubic(3.0), ["Si"], [[0, 0, 0]]).to(filename=str(d / "s.json"))
        (d / "volumes").mkdir()
        (d / "volumes" / "v99.json").write_text("{}")  # left by an earlier run
        volumes(argparse.Namespace(structure=d / "s.json", max_strain=0.05, frames=6, out=d / "volumes"))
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
        assert res["n_points"] == 7 and set(res["models"]) == set(MODELS), res
        pts = list(csv.DictReader((d / "p.csv").open()))
        assert len(pts) == 7 and abs(float(pts[3]["linear_strain"])) < 1e-9, pts  # the relaxed cell
        assert max(abs(float(r["bm_residual_meV_per_atom"])) for r in pts) < 0.01, pts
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
    v.add_argument("--max-strain", type=float, default=0.05)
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

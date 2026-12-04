"""Proof steps for the materials conventions: relax, strain, static, EOS fit.

Each step calls one atomate2 job in-process through `.original` (no jobflow
store, no run folder). Structures move between tasks as pymatgen JSON.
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


def relax(a: argparse.Namespace) -> None:
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker

    maker = ForceFieldRelaxMaker(force_field_name=a.ff, relax_kwargs={"fmax": a.fmax})
    doc = maker.make.original(maker, Structure.from_file(a.structure))
    doc.output.structure.to(filename=str(a.out))
    print(f"relaxed {doc.output.structure.formula} V={doc.output.structure.volume:.3f} "
          f"E={doc.output.energy:.5f} eV")


def strains(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.eos import _apply_strain_to_structure

    s = Structure.from_file(a.structure)
    eps = np.linspace(-a.max_strain, a.max_strain, a.n)
    ts = _apply_strain_to_structure(s, [(np.eye(3) * (1 + e)).tolist() for e in eps])
    a.out.mkdir(parents=True, exist_ok=True)
    for i, t in enumerate(ts):
        # Slot names come from the file name up to its first dot: no dots here.
        t.final_structure.to(filename=str(a.out / f"v{i}.json"))
    print(f"wrote {len(ts)} strained structures to {a.out}")


def static(a: argparse.Namespace) -> None:
    import torch
    from atomate2.forcefields.jobs import ForceFieldStaticMaker

    maker = ForceFieldStaticMaker(force_field_name=a.ff)
    s = Structure.from_file(a.structure)
    doc = maker.make.original(maker, s)
    a.out.mkdir(parents=True, exist_ok=True)
    # dumpfn handles numpy/float32 values that json.dumps rejects.
    dumpfn({"volume": s.volume, "energy": doc.output.energy, "stress": doc.output.stress,
            "structure": doc.output.structure}, a.out / "static.json")
    print(f"static V={s.volume:.3f} E={doc.output.energy:.5f} torch_threads={torch.get_num_threads()}")


def fit(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.eos import PostProcessEosEnergy

    rows = sorted((loadfn(p) for p in a.statics.glob("*/static.json")), key=lambda r: r["volume"])
    pp = PostProcessEosEnergy()
    pp.fit({"relax": {"energy": [r["energy"] for r in rows], "volume": [r["volume"] for r in rows]}})
    bm = pp.results["relax"]["EOS"]["birch_murnaghan"]
    a.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with a.out_csv.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["volume_A3", "energy_eV"])
        w.writerows([round(r["volume"], 4), round(r["energy"], 6)] for r in rows)
    summary = {"n_points": len(rows), "V0_A3": bm["v0"], "E0_eV": bm["e0"],
               "B0_GPa": bm["b0 GPa"], "B1": bm["b1"]}
    a.out_json.write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary))


def selftest() -> None:
    """Strain and fit on a synthetic Birch-Murnaghan curve; no force field needed."""
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        Structure(Lattice.cubic(3.0), ["Si"], [[0, 0, 0]]).to(filename=str(d / "s.json"))
        strains(argparse.Namespace(structure=d / "s.json", n=5, max_strain=0.03, out=d / "strained"))
        vols = [Structure.from_file(p).volume for p in sorted((d / "strained").glob("*.json"))]
        assert len(vols) == 5 and vols[0] < 27 < vols[-1], vols
        for i, v in enumerate(vols):
            slot = d / "statics" / f"v{i}"
            slot.mkdir(parents=True)
            # E(V) for V0=27, B0=0.6 eV/A3 (~96 GPa), B'=4, E0=-5.
            eta = (27 / v) ** (2 / 3)
            e = -5 + 9 * 27 * 0.6 / 16 * ((eta - 1) ** 3 * 4 + (eta - 1) ** 2 * (6 - 4 * eta))
            dumpfn({"volume": v, "energy": e}, slot / "static.json")
        fit(argparse.Namespace(statics=d / "statics", out_csv=d / "eos.csv", out_json=d / "eos.json"))
        res = json.loads((d / "eos.json").read_text())
        assert abs(res["V0_A3"] - 27) < 0.05 and abs(res["B0_GPa"] - 96.1) < 1, res
    print("selftest ok")


def main() -> None:
    if "--selftest" in sys.argv:
        selftest()
        return
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("relax")
    r.add_argument("--structure", type=Path, required=True)
    r.add_argument("--ff", required=True)
    r.add_argument("--fmax", type=float, default=1e-3)
    r.add_argument("--out", type=Path, required=True)
    s = sub.add_parser("strains")
    s.add_argument("--structure", type=Path, required=True)
    s.add_argument("--n", type=int, default=5)
    s.add_argument("--max-strain", type=float, default=0.03)
    s.add_argument("--out", type=Path, required=True)
    t = sub.add_parser("static")
    t.add_argument("--structure", type=Path, required=True)
    t.add_argument("--ff", required=True)
    t.add_argument("--out", type=Path, required=True)
    f = sub.add_parser("fit")
    f.add_argument("--statics", type=Path, required=True)
    f.add_argument("--out-csv", type=Path, required=True)
    f.add_argument("--out-json", type=Path, required=True)
    a = p.parse_args()
    {"relax": relax, "strains": strains, "static": static, "fit": fit}[a.cmd](a)


if __name__ == "__main__":
    main()

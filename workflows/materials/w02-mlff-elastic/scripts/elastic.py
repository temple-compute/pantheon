"""Elastic tensor steps from atomate2's ElasticMaker, one job per call.

relax   tight cell relax; its stress is the equilibrium stress
deform  generate_elastic_deformations; one item file per deformation
strain  fixed-cell relax of one deformed structure (one map clone)
fit     fit_elastic_tensor; writes the document, the 6x6 tensor and a summary

Each step calls the atomate2 job through `.original` (no jobflow store).
"""

import argparse
import csv
import json
import shutil
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np
from monty.serialization import dumpfn, loadfn
from pymatgen.core import Lattice, Structure

warnings.filterwarnings("ignore", category=UserWarning)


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


def _maker(ff: str, fmax: float, relax_cell: bool):
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker

    # Same kwargs as atomate2's _DEFAULT_RELAX_KWARGS for ElasticMaker, except symprec for the
    # fixed-cell strain relax: at 1e-2 a cell strained by 0.0025 still reads as cubic and
    # FixSymmetry makes its stress hydrostatic.
    return ForceFieldRelaxMaker(force_field_name=ff, relax_cell=relax_cell,
                                relax_kwargs={"fmax": fmax}, fix_symmetry=True,
                                symprec=1e-2 if relax_cell else 1e-5)


def _relax(ff: str, fmax: float, relax_cell: bool, s: Structure):
    m = _maker(ff, fmax, relax_cell)
    doc = m.make.original(m, s)
    # ForceFieldRelaxMaker returns normally when it runs out of steps; stop instead.
    if not doc.is_force_converged:
        raise SystemExit(f"relax did not reach fmax={fmax} in {m.steps} steps")
    return doc


def relax(a: argparse.Namespace) -> None:
    doc = _relax(a.ff, a.fmax, True, read_structure(a.structure))
    s = doc.output.structure
    a.out.parent.mkdir(parents=True, exist_ok=True)
    s.to(filename=str(a.out))
    # Raw force-field stress (kBar); fit_elastic_tensor converts it.
    dumpfn({"stress": doc.output.stress, "energy": doc.output.energy}, a.out_eq)
    print(f"relaxed {s.formula} a={s.lattice.abc[0]:.5f} V={s.volume:.4f} E={doc.output.energy:.6f} eV "
          f"converged={doc.is_force_converged} stress_kbar={np.round(doc.output.stress, 4).tolist()}")


def deform(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.elastic import generate_elastic_deformations
    from pymatgen.transformations.standard_transformations import DeformStructureTransformation

    s = Structure.from_file(a.structure)
    defs = generate_elastic_deformations.original(
        s, order=2, symprec=a.symprec, sym_reduce=True,
        strain_magnitudes=np.linspace(-a.max_strain, a.max_strain, int(a.n_strains)))
    # The map takes every file here as an item: drop files left by an earlier run.
    shutil.rmtree(a.out, ignore_errors=True)
    a.out.mkdir(parents=True)
    for i, d in enumerate(defs):
        ds = DeformStructureTransformation(deformation=d).apply_transformation(s)
        # Slot names come from the file name up to its first dot: no dots here.
        dumpfn({"structure": ds, "deformation": np.asarray(d).tolist()}, a.out / f"d{i:02d}.json")
    print(f"wrote {len(defs)} deformations to {a.out}")


def strain(a: argparse.Namespace) -> None:
    item = loadfn(a.item)
    doc = _relax(a.ff, a.fmax, False, item["structure"])
    a.out.mkdir(parents=True, exist_ok=True)
    dumpfn({"stress": doc.output.stress, "deformation": item["deformation"],
            "energy": doc.output.energy}, a.out / "stress.json")
    print(f"strained relax E={doc.output.energy:.6f} eV stress_kbar={np.round(doc.output.stress, 3).tolist()}")


def fit(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.elastic import fit_elastic_tensor

    s = Structure.from_file(a.structure)
    eq = loadfn(a.eq)["stress"]
    slots = sorted(a.strains.glob("*/stress.json"))
    data = []
    for p in slots:
        d = loadfn(p)
        name = p.parent.name
        data.append({"stress": d["stress"], "deformation": d["deformation"], "uuid": name, "job_dir": name})
    # Force-field stress needs no sign change (ElasticMaker.stress_sign_correction = 1.0).
    doc = fit_elastic_tensor.original(s, data, equilibrium_stress=eq, order=2,
                                      symprec=a.symprec, stress_sign_factor=1.0)
    a.out_doc.parent.mkdir(parents=True, exist_ok=True)
    dumpfn(doc, a.out_doc)
    c = np.array(doc.elastic_tensor.ieee_format)
    with a.out_tensor.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["C_GPa", *(f"{j}" for j in range(1, 7))])
        w.writerows([i + 1, *(round(float(x), 2) for x in row)] for i, row in enumerate(c))
    with a.out_points.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["point", *(f"strain_{k}" for k in range(1, 7)), *(f"stress_GPa_{k}" for k in range(1, 7))])
        for i, (e, t) in enumerate(zip(doc.fitting_data.strains, doc.fitting_data.cauchy_stresses, strict=True)):
            w.writerow([i, *(round(x, 6) for x in _voigt(e)), *(round(x, 4) for x in _voigt(t))])
    eig = np.linalg.eigvalsh((c + c.T) / 2)
    p = doc.derived_properties
    summary = {
        "formula": s.composition.reduced_formula, "n_sites": len(s), "volume_A3": round(s.volume, 4),
        "n_deformations": len(data), "n_fit_points": len(doc.fitting_data.strains),
        "C11_GPa": round(c[0, 0], 2), "C12_GPa": round(c[0, 1], 2), "C44_GPa": round(c[3, 3], 2),
        "K_VRH_GPa": round(p.k_vrh, 2), "G_VRH_GPa": round(p.g_vrh, 2),
        "K_Voigt_GPa": round(p.k_voigt, 2), "K_Reuss_GPa": round(p.k_reuss, 2),
        "G_Voigt_GPa": round(p.g_voigt, 2), "G_Reuss_GPa": round(p.g_reuss, 2),
        "Young_GPa": round(p.y_mod / 1e9, 2), "Poisson": round(p.homogeneous_poisson, 4),
        "universal_anisotropy": round(p.universal_anisotropy, 4),
        "min_eigenvalue_GPa": round(float(eig.min()), 2),
        # Born stability in its general form: C positive definite.
        "stable": bool(eig.min() > 0),
        "fitting_method": doc.fitting_method,
    }
    a.out_json.write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary))


def _voigt(m) -> list[float]:
    m = np.asarray(m)
    return [m[0, 0], m[1, 1], m[2, 2], m[1, 2], m[0, 2], m[0, 1]]


def selftest() -> None:
    """Deform Si, fake stresses from a known cubic C, fit it back. No force field."""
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
    from pymatgen.analysis.elasticity import Deformation, ElasticTensor

    c_true = ElasticTensor.from_voigt([[166, 64, 64, 0, 0, 0], [64, 166, 64, 0, 0, 0], [64, 64, 166, 0, 0, 0],
                                       [0, 0, 0, 80, 0, 0], [0, 0, 0, 0, 80, 0], [0, 0, 0, 0, 0, 80]])
    si = Structure(Lattice.cubic(5.43), ["Si"] * 8, [[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0],
                   [.25, .25, .25], [.25, .75, .75], [.75, .25, .75], [.75, .75, .25]])
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        si.to(filename=str(d / "s.json"))
        (d / "deformed").mkdir()
        (d / "deformed" / "d99.json").write_text("{}")  # left by an earlier run
        deform(argparse.Namespace(structure=d / "s.json", max_strain=0.01, n_strains=5, symprec=0.1,
                                  out=d / "deformed"))
        items = sorted((d / "deformed").glob("*.json"))
        assert len(items) == 6, len(items)  # 24 strains reduced by cubic symmetry
        for p in items:
            it = loadfn(p)
            e = Deformation(it["deformation"]).green_lagrange_strain
            # kBar, VASP sign: from_stresses applies -0.1 to get GPa.
            stress = -10 * c_true.calculate_stress(e)
            slot = d / "strains" / p.stem
            slot.mkdir(parents=True)
            dumpfn({"stress": np.asarray(stress).tolist(), "deformation": it["deformation"]}, slot / "stress.json")
        dumpfn({"stress": np.zeros((3, 3)).tolist(), "energy": 0.0}, d / "eq.json")
        fit(argparse.Namespace(structure=d / "s.json", eq=d / "eq.json", strains=d / "strains", symprec=0.1,
                               out_doc=d / "elastic.json", out_tensor=d / "c.csv", out_points=d / "p.csv",
                               out_json=d / "summary.json"))
        r = json.loads((d / "summary.json").read_text())
        for k, v in {"C11_GPa": 166, "C12_GPa": 64, "C44_GPa": 80, "K_VRH_GPa": 98}.items():
            assert abs(r[k] - v) < 2, (k, r[k])
        assert r["stable"] and r["n_deformations"] == 6, r
        assert len((d / "c.csv").read_text().splitlines()) == 7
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
    r.add_argument("--fmax", type=float, required=True)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--out-eq", type=Path, required=True)
    d = sub.add_parser("deform")
    d.add_argument("--structure", type=Path, required=True)
    d.add_argument("--max-strain", type=float, required=True)
    d.add_argument("--n-strains", type=float, required=True)
    d.add_argument("--symprec", type=float, required=True)
    d.add_argument("--out", type=Path, required=True)
    s = sub.add_parser("strain")
    s.add_argument("--item", type=Path, required=True)
    s.add_argument("--ff", required=True)
    s.add_argument("--fmax", type=float, required=True)
    s.add_argument("--out", type=Path, required=True)
    f = sub.add_parser("fit")
    f.add_argument("--structure", type=Path, required=True)
    f.add_argument("--eq", type=Path, required=True)
    f.add_argument("--strains", type=Path, required=True)
    f.add_argument("--symprec", type=float, required=True)
    f.add_argument("--out-doc", type=Path, required=True)
    f.add_argument("--out-tensor", type=Path, required=True)
    f.add_argument("--out-points", type=Path, required=True)
    f.add_argument("--out-json", type=Path, required=True)
    a = p.parse_args()
    {"relax": relax, "deform": deform, "strain": strain, "fit": fit}[a.cmd](a)


if __name__ == "__main__":
    main()

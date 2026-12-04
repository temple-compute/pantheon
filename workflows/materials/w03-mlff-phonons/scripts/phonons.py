"""W-62 phonon steps: relax, displacements, static per displacement, postprocess.

Each step calls one atomate2 job in-process through `.original` (no jobflow
store, no run folder), as in atomate2's PhononMaker
(atomate2/common/flows/phonons.py). Structures move as pymatgen JSON.

Usage:
    phonons.py relax --structure in.cif --ff MACE-MP-0 --fmax 1e-5 --out relaxed.json --energy unit_static.json
    phonons.py displacements --structure relaxed.json --min-length 10 --prefer-90-degrees false
        --displacement 0.01 --out displacements/ --setup phonon_setup.json
    phonons.py static --structure displacements/d000.json --ff MACE-MP-0 --out statics/d000/
    phonons.py postprocess --structure relaxed.json --setup phonon_setup.json --energy unit_static.json
        --statics statics/ --ff MACE-MP-0 --out phonopy/ --thermal thermal.csv --summary summary.json
    phonons.py --selftest
"""

import argparse
import csv
import json
import os
import shutil
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np
from monty.serialization import dumpfn, loadfn
from pymatgen.core import Structure

warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=FutureWarning)

# PhononMaker defaults (atomate2 0.1.8) that this workflow keeps fixed.
FIXED = {
    "sym_reduce": True,
    "symprec": 1e-3,  # SETTINGS.PHONON_SYMPREC
    "use_symmetrized_structure": None,
    "kpath_scheme": "seekpath",
    "code": "forcefields",
}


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


def relax(a: argparse.Namespace) -> None:
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker, ForceFieldStaticMaker

    rm = ForceFieldRelaxMaker(force_field_name=a.ff, relax_kwargs={"fmax": a.fmax})
    doc = rm.make.original(rm, read_structure(a.structure))
    # ForceFieldRelaxMaker returns normally when it runs out of steps; stop instead.
    if not doc.is_force_converged:
        raise SystemExit(f"relax did not reach fmax={a.fmax} in {rm.steps} steps")
    s = doc.output.structure
    # PhononMaker's static_energy_maker: the unit-cell energy for total_dft_energy.
    sm = ForceFieldStaticMaker(force_field_name=a.ff)
    energy = sm.make.original(sm, s).output.energy
    a.out.parent.mkdir(parents=True, exist_ok=True)
    s.to(filename=str(a.out))
    dumpfn({"energy": energy, "n_ionic_steps": len(doc.output.ionic_steps)}, a.energy)
    print(f"relaxed {s.formula} a,b,c={tuple(round(x, 4) for x in s.lattice.abc)} "
          f"V={s.volume:.3f} E={energy:.5f} eV ({len(doc.output.ionic_steps)} steps)")


def displacements(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.phonons import generate_phonon_displacements, get_supercell_size

    s = Structure.from_file(a.structure)
    matrix = np.asarray(get_supercell_size.original(s, a.min_length, None, a.prefer_90_degrees)).tolist()
    setup = {"supercell_matrix": matrix, "displacement": a.displacement, **FIXED}
    cells = generate_phonon_displacements.original(s, **setup)
    # The map takes every file here as an item: drop files left by an earlier run.
    shutil.rmtree(a.out, ignore_errors=True)
    a.out.mkdir(parents=True)
    for i, c in enumerate(cells):
        # Slot names stop at the first dot; zero padding keeps name order = phonopy order.
        c.to(filename=str(a.out / f"d{i:03d}.json"))
    a.setup.parent.mkdir(parents=True, exist_ok=True)
    dumpfn({**setup, "n_displacements": len(cells), "n_supercell_atoms": len(cells[0])}, a.setup)
    print(f"supercell {matrix} ({len(cells[0])} atoms), {len(cells)} displacements")


def static(a: argparse.Namespace) -> None:
    import torch
    from atomate2.forcefields.jobs import ForceFieldStaticMaker

    index = int(a.structure.name.split(".")[0].lstrip("d"))
    maker = ForceFieldStaticMaker(force_field_name=a.ff)
    doc = maker.make.original(maker, Structure.from_file(a.structure))
    a.out.mkdir(parents=True, exist_ok=True)
    dumpfn({"index": index, "forces": doc.output.forces, "energy": doc.output.energy}, a.out / "forces.json")
    print(f"displacement {index}: E={doc.output.energy:.5f} eV "
          f"max|F|={np.abs(doc.output.forces).max():.4f} eV/A torch_threads={torch.get_num_threads()}")


def load_forces(statics: Path, n: int) -> list:
    """Forces in phonopy displacement order; fails unless indices are exactly 0..n-1."""
    rows = sorted((loadfn(p) for p in statics.glob("*/forces.json")), key=lambda r: r["index"])
    got = [r["index"] for r in rows]
    if got != list(range(n)):
        raise ValueError(f"expected displacements 0..{n - 1}, got {got}")
    return [r["forces"] for r in rows]


def postprocess(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.phonons import generate_frequencies_eigenvectors

    s = Structure.from_file(a.structure)
    setup = loadfn(a.setup)
    n = setup.pop("n_displacements")
    natoms_sc = setup.pop("n_supercell_atoms")
    forces = load_forces(a.statics, n)
    energy = loadfn(a.energy)["energy"]
    a.out.mkdir(parents=True, exist_ok=True)
    for p in (a.thermal, a.summary):
        p.parent.mkdir(parents=True, exist_ok=True)
    thermal, summary = a.thermal.resolve(), a.summary.resolve()
    cwd = Path.cwd()
    os.chdir(a.out)  # phonopy.yaml, band/DOS yaml and PDFs are written to the cwd
    try:
        doc = generate_frequencies_eigenvectors.original(
            structure=s,
            displacement_data={"forces": forces, "dirs": [None] * n, "uuids": [str(i) for i in range(n)]},
            total_dft_energy=energy,
            epsilon_static=None,
            born=None,
            phonon_doc_schema="atomate2",
            static_run_job_dir=None,
            static_run_uuid=None,
            born_run_job_dir=None,
            born_run_uuid=None,
            optimization_run_job_dir=None,
            optimization_run_uuid=None,
            create_thermal_displacements=False,
            store_force_constants=True,
            **setup,
        )
        dumpfn(doc, "phonon_doc.json")
    finally:
        os.chdir(cwd)

    t = doc.temperatures
    with thermal.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["T_K", "F_kJ_mol", "S_J_K_mol", "Cv_J_K_mol", "U_kJ_mol"])
        for i in range(len(t)):
            w.writerow([t[i], round(doc.free_energies[i] / 1000, 5), round(doc.entropies[i], 4),
                        round(doc.heat_capacities[i], 4), round(doc.internal_energies[i] / 1000, 5)])
    bands = np.asarray(doc.phonon_bandstructure.bands)
    i300 = t.index(300) if 300 in t else None
    info = {
        "formula": s.composition.reduced_formula,
        "force_field": a.ff,
        "lattice_abc_A": [round(x, 4) for x in s.lattice.abc],
        "volume_A3": round(s.volume, 4),
        "supercell_matrix": setup["supercell_matrix"],
        "supercell_atoms": natoms_sc,
        "n_displacements": n,
        "displacement_A": setup["displacement"],
        "energy_eV_per_fu": round(doc.total_dft_energy, 6),
        "has_imaginary_modes": bool(doc.has_imaginary_modes),
        "min_frequency_THz": round(float(bands.min()), 4),
        "max_frequency_THz": round(float(bands.max()), 4),
        "zero_point_energy_kJ_mol": round(doc.free_energies[0] / 1000, 4),
    }
    if i300 is not None:
        info |= {"F_300K_kJ_mol": round(doc.free_energies[i300] / 1000, 4),
                 "S_300K_J_K_mol": round(doc.entropies[i300], 4),
                 "Cv_300K_J_K_mol": round(doc.heat_capacities[i300], 4)}
    summary.write_text(json.dumps(info, indent=2))
    print(json.dumps(info))


def emt_fixture(d: Path) -> argparse.Namespace:
    """Run displacements on fcc Cu with ASE's EMT forces; returns postprocess args."""
    from ase.calculators.emt import EMT
    from pymatgen.core import Lattice
    from pymatgen.io.ase import AseAtomsAdaptor

    cu = Structure(Lattice.cubic(3.59), ["Cu"] * 4, [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
    cu = cu.get_primitive_structure()
    cu.to(filename=str(d / "relaxed.json"))
    (d / "disp").mkdir()
    (d / "disp" / "d999.json").write_text("{}")  # left by an earlier run
    displacements(argparse.Namespace(structure=d / "relaxed.json", min_length=7.0, prefer_90_degrees=False,
                                     displacement=0.01, out=d / "disp", setup=d / "setup.json"))
    for f in sorted((d / "disp").glob("*.json")):
        atoms = AseAtomsAdaptor.get_atoms(Structure.from_file(f))
        atoms.calc = EMT()
        (d / "statics" / f.stem).mkdir(parents=True)
        dumpfn({"index": int(f.stem[1:]), "forces": atoms.get_forces().tolist()}, d / "statics" / f.stem / "forces.json")
    atoms = AseAtomsAdaptor.get_atoms(cu)
    atoms.calc = EMT()
    dumpfn({"energy": atoms.get_potential_energy()}, d / "unit.json")
    return argparse.Namespace(structure=d / "relaxed.json", setup=d / "setup.json", energy=d / "unit.json",
                              statics=d / "statics", ff="EMT", out=d / "phonopy",
                              thermal=d / "thermal.csv", summary=d / "summary.json")


def selftest() -> None:
    """Displacements -> postprocess on Cu/EMT; no force field needed."""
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
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        postprocess(emt_fixture(d))
        n = loadfn(d / "setup.json")["n_displacements"]
        assert n == len(list((d / "disp").glob("*.json"))) >= 1, n
        info = json.loads((d / "summary.json").read_text())
        assert not info["has_imaginary_modes"], info
        assert (d / "phonopy" / "phonopy.yaml").exists() and (d / "phonopy" / "phonon_doc.json").exists()
        rows = list(csv.DictReader((d / "thermal.csv").open()))
        cv1000 = float(next(r for r in rows if float(r["T_K"]) == 1000)["Cv_J_K_mol"])
        # Dulong-Petit: 3R per atom; Cu has one atom per formula unit.
        assert abs(cv1000 - 3 * 8.314462) / (3 * 8.314462) < 0.03, cv1000
        # A wrong index set must stop the fit.
        dumpfn({"index": n + 4, "forces": []}, d / "statics" / "d000" / "forces.json")
        try:
            load_forces(d / "statics", n)
        except ValueError:
            pass
        else:
            raise AssertionError("load_forces accepted a broken index set")
    print("phonons.py selftest: OK")


def main() -> None:
    if "--selftest" in sys.argv:
        selftest()
        return
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("relax")
    r.add_argument("--structure", type=Path, required=True)
    r.add_argument("--ff", required=True)
    r.add_argument("--fmax", type=float, default=1e-5)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--energy", type=Path, required=True)
    g = sub.add_parser("displacements")
    g.add_argument("--structure", type=Path, required=True)
    g.add_argument("--min-length", type=float, default=10.0)
    g.add_argument("--prefer-90-degrees", type=lambda v: v.lower() == "true", default=False)
    g.add_argument("--displacement", type=float, default=0.01)
    g.add_argument("--out", type=Path, required=True)
    g.add_argument("--setup", type=Path, required=True)
    t = sub.add_parser("static")
    t.add_argument("--structure", type=Path, required=True)
    t.add_argument("--ff", required=True)
    t.add_argument("--out", type=Path, required=True)
    q = sub.add_parser("postprocess")
    q.add_argument("--structure", type=Path, required=True)
    q.add_argument("--setup", type=Path, required=True)
    q.add_argument("--energy", type=Path, required=True)
    q.add_argument("--statics", type=Path, required=True)
    q.add_argument("--ff", required=True)
    q.add_argument("--out", type=Path, required=True)
    q.add_argument("--thermal", type=Path, required=True)
    q.add_argument("--summary", type=Path, required=True)
    a = p.parse_args()
    {"relax": relax, "displacements": displacements, "static": static, "postprocess": postprocess}[a.cmd](a)


if __name__ == "__main__":
    main()

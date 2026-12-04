"""W-64 QHA steps: relax, volumes, displacements, static, phonons, qha.

Each step calls atomate2 jobs in-process through `.original` (no jobflow store,
no run folder), as in atomate2's ForceFieldQhaMaker
(atomate2/common/flows/qha.py). Structures move as pymatgen JSON.

Usage:
    qha.py relax --structure in.cif --ff MACE-MP-0 --out relaxed.json
    qha.py volumes --structure relaxed.json --ff MACE-MP-0 --max-strain 0.05 --frames 6 --out volumes.json
    qha.py displacements --volumes volumes.json --min-length 10 --prefer-90-degrees false
        --out supercells/ --setup phonon_setup.json
    qha.py static --structure supercells/v00_d000.json --ff MACE-MP-0 --out statics/v00_d000/
    qha.py phonons --volumes volumes.json --setup phonon_setup.json --statics statics/
        --out phonon_runs/ --table phonon_volumes.csv
    qha.py qha --volumes volumes.json --phonons phonon_runs/ --ff MACE-MP-0 --eos vinet --pressure 0
        --ignore-imaginary false --out qha_files/ --table qha.csv --summary summary.json
    qha.py --selftest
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

# ForceFieldQhaMaker.from_force_field_name relax settings (atomate2 0.1.8).
RELAX = {"steps": 5000, "relax_kwargs": {"fmax": 1e-5}}
# PhononMaker defaults that this workflow keeps fixed.
FIXED = {
    "displacement": 0.01,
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


def as_bool(v: str) -> bool:
    return v.strip().lower() == "true"


def converged(doc, maker):
    """ForceFieldRelaxMaker returns normally when it runs out of steps; stop instead."""
    if not doc.is_force_converged:
        raise SystemExit(f"relax did not reach fmax={maker.relax_kwargs.get('fmax', 0.1)} in {maker.steps} steps")
    return doc


def relax(a: argparse.Namespace) -> None:
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker

    maker = ForceFieldRelaxMaker(force_field_name=a.ff, **RELAX)
    doc = converged(maker.make.original(maker, read_structure(a.structure)), maker)
    s = doc.output.structure
    a.out.parent.mkdir(parents=True, exist_ok=True)
    s.to(filename=str(a.out))
    print(f"relaxed {s.formula} abc={tuple(round(x, 4) for x in s.lattice.abc)} V={s.volume:.3f} "
          f"E={doc.output.energy:.5f} eV ({len(doc.output.ionic_steps)} steps)")


def strains(max_strain: float, frames: int) -> np.ndarray:
    """CommonEosMaker strain grid; an exact 0 is nudged since the relaxed cell is already a point."""
    eps, delta = np.linspace(-max_strain, max_strain, frames, retstep=True)
    zero = np.abs(eps) < 1e-15
    if zero.any():
        eps[zero] += delta / (zero.sum() + 1.0) * np.linspace(-1.0, 1.0, zero.sum())
    return eps


def write_volumes(cells: list[tuple[float, Structure, float]], out: Path) -> None:
    """cells: (strain, structure, energy); strain 0.0 marks the relaxed cell. Sorted by volume."""
    cells = sorted(cells, key=lambda c: c[1].volume)
    rows = [{"label": f"v{i:02d}", "strain": float(e), "equilibrium": e == 0.0, "volume": s.volume,
             "energy": float(en), "structure": s} for i, (e, s, en) in enumerate(cells)]
    out.parent.mkdir(parents=True, exist_ok=True)
    dumpfn(rows, out)


def volumes(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.eos import _apply_strain_to_structure
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker, ForceFieldStaticMaker

    s0 = Structure.from_file(a.structure)
    eps = strains(a.max_strain, a.frames)
    ts = _apply_strain_to_structure(s0, [(np.eye(3) * (1 + e)).tolist() for e in eps])
    # eos_relax_maker: fixed-volume relax per strained cell; then PhononMaker's static_energy_maker.
    rm = ForceFieldRelaxMaker(force_field_name=a.ff, relax_cell=False, **RELAX)
    sm = ForceFieldStaticMaker(force_field_name=a.ff)
    cells = [(0.0, s0)]
    for e, t in zip(eps, ts, strict=True):
        cells.append((e, converged(rm.make.original(rm, t.final_structure), rm).output.structure))
    out = []
    for e, s in cells:
        energy = sm.make.original(sm, s).output.energy
        out.append((e, s, energy))
        print(f"strain {e:+.4f} V={s.volume:.3f} E={energy:.5f} eV")
    write_volumes(out, a.out)


def displacements(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.phonons import generate_phonon_displacements
    from atomate2.common.jobs.qha import get_supercell_size

    rows = loadfn(a.volumes)
    eq = next(r["structure"] for r in rows if r["equilibrium"])
    # One supercell matrix for every volume, from the relaxed cell (as in CommonQhaMaker).
    matrix = np.asarray(get_supercell_size.original({"relax": {"structure": [eq]}}, a.min_length, None,
                                                    a.prefer_90_degrees)).tolist()
    # The map takes every file here as an item: drop files left by an earlier run.
    shutil.rmtree(a.out, ignore_errors=True)
    a.out.mkdir(parents=True)
    counts = {}
    for r in rows:
        cells = generate_phonon_displacements.original(r["structure"], supercell_matrix=matrix, **FIXED)
        counts[r["label"]] = len(cells)
        for i, c in enumerate(cells):
            # Slot names stop at the first dot; zero padding keeps name order = phonopy order.
            c.to(filename=str(a.out / f"{r['label']}_d{i:03d}.json"))
    a.setup.parent.mkdir(parents=True, exist_ok=True)
    dumpfn({"supercell_matrix": matrix, **FIXED, "n_displacements": counts,
            "n_supercell_atoms": len(cells[0])}, a.setup)
    print(f"supercell {matrix} ({len(cells[0])} atoms), displacements per volume {counts}")


def static(a: argparse.Namespace) -> None:
    import torch
    from atomate2.forcefields.jobs import ForceFieldStaticMaker

    label, disp = a.structure.name.split(".")[0].split("_")
    maker = ForceFieldStaticMaker(force_field_name=a.ff)
    doc = maker.make.original(maker, Structure.from_file(a.structure))
    a.out.mkdir(parents=True, exist_ok=True)
    dumpfn({"volume": label, "index": int(disp.lstrip("d")), "forces": doc.output.forces,
            "energy": doc.output.energy}, a.out / "forces.json")
    print(f"{label} displacement {disp}: E={doc.output.energy:.5f} eV "
          f"max|F|={np.abs(doc.output.forces).max():.4f} eV/A torch_threads={torch.get_num_threads()}")


def load_forces(statics: Path, label: str, n: int) -> list:
    """Forces of one volume in phonopy order; fails unless indices are exactly 0..n-1."""
    rows = sorted((r for r in (loadfn(p) for p in statics.glob("*/forces.json")) if r["volume"] == label),
                  key=lambda r: r["index"])
    got = [r["index"] for r in rows]
    if got != list(range(n)):
        raise ValueError(f"{label}: expected displacements 0..{n - 1}, got {got}")
    return [r["forces"] for r in rows]


def phonons(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.phonons import generate_frequencies_eigenvectors

    rows = loadfn(a.volumes)
    setup = loadfn(a.setup)
    counts = setup.pop("n_displacements")
    setup.pop("n_supercell_atoms")
    a.table.parent.mkdir(parents=True, exist_ok=True)
    table = a.table.resolve()
    statics = a.statics.resolve()
    cwd = Path.cwd()
    out = []
    for r in rows:
        n = counts[r["label"]]
        forces = load_forces(statics, r["label"], n)
        d = a.out / r["label"]
        d.mkdir(parents=True, exist_ok=True)
        os.chdir(d)  # phonopy.yaml, band/DOS yaml and PDFs are written to the cwd
        try:
            doc = generate_frequencies_eigenvectors.original(
                structure=r["structure"],
                displacement_data={"forces": forces, "dirs": [None] * n, "uuids": [str(i) for i in range(n)]},
                total_dft_energy=r["energy"],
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
                store_force_constants=False,  # as ForceFieldQhaMaker; the QHA reads only the thermal data
                **setup,
            )
            dumpfn(doc, "phonon_doc.json")
        finally:
            os.chdir(cwd)
        bands = np.asarray(doc.phonon_bandstructure.bands)
        t = list(doc.temperatures)
        f300 = round(doc.free_energies[t.index(300)] / 1000, 5) if 300 in t else ""
        out.append([r["label"], round(r["strain"], 4), round(doc.volume_per_formula_unit, 4),
                    round(doc.total_dft_energy, 6), bool(doc.has_imaginary_modes),
                    round(float(bands.min()), 4), round(float(bands.max()), 4), f300])
        print(f"{r['label']} V/fu={doc.volume_per_formula_unit:.3f} imaginary={doc.has_imaginary_modes} "
              f"min={bands.min():.3f} THz")
    with table.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["volume", "strain", "V_A3_per_fu", "E_eV_per_fu", "imaginary_modes",
                    "min_freq_THz", "max_freq_THz", "F_vib_300K_kJ_mol"])
        w.writerows(out)


def qha(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.qha import analyze_free_energy, calc_thermo_data
    from phonopy.physical_units import get_physical_units

    rows = loadfn(a.volumes)
    eq = next(r["structure"] for r in rows if r["equilibrium"])
    docs = [loadfn(a.phonons / r["label"] / "phonon_doc.json") for r in rows]
    summaries = calc_thermo_data.original(docs)
    for p in (a.table, a.summary):
        p.parent.mkdir(parents=True, exist_ok=True)
    table, summary = a.table.resolve(), a.summary.resolve()
    a.out.mkdir(parents=True, exist_ok=True)
    cwd = Path.cwd()
    os.chdir(a.out)  # phonopy QHA plots and .dat files are written to the cwd
    try:
        doc = analyze_free_energy.original(summaries, structure=eq, t_max=None, pressure=a.pressure or None,
                                           ignore_imaginary_modes=a.ignore_imaginary, eos_type=a.eos)
        dumpfn(doc, "qha_doc.json")
    finally:
        os.chdir(cwd)

    cols = {
        "V_A3_per_fu": doc.volume_temperature,
        "alphaV_1e-6_per_K": [x * 1e6 for x in doc.thermal_expansion],
        "G_eV_per_fu": doc.gibbs_temperature,
        "B_GPa": doc.bulk_modulus_temperature,
        "Cp_J_K_mol": doc.heat_capacity_p_numerical,
        "gamma": doc.gruneisen_temperature,
    }
    # phonopy trims the top of the temperature range, by a different amount per quantity.
    n = min(len(v) for v in cols.values())
    temps = doc.temperatures[:n]
    if bad := [k for k, v in cols.items() if not np.all(np.isfinite(np.asarray(v[:n], dtype=float)))]:
        raise SystemExit(f"QHA gave non-finite {', '.join(bad)}; check the volumes in phonon_volumes.csv")
    with table.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["T_K", *cols])
        for i in range(n):
            w.writerow([temps[i], *(round(float(v[i]), 6) for v in cols.values())])

    used = [r["label"] for r, d in zip(rows, docs, strict=True) if a.ignore_imaginary or not d.has_imaginary_modes]
    info = {
        "formula": eq.composition.reduced_formula,
        "force_field": a.ff,
        "eos": a.eos,
        "pressure_GPa": a.pressure,
        "n_volumes": len(rows),
        "volumes_in_fit": used,
        "formula_units_per_cell": doc.formula_units,
        "supercell_matrix": doc.supercell_matrix,
        # PhonopyQHA.bulk_modulus: E(V) fit without phonons, in eV/A^3.
        "B_static_GPa": round(float(doc.bulk_modulus) * get_physical_units().EVAngstromToGPa, 3),
        "T_max_K": float(temps[-1]),
    }
    for t in (0, 300):
        if t in temps:
            i = temps.index(t)
            info |= {f"{k}_{t}K": round(float(v[i]), 5) for k, v in cols.items()}
    summary.write_text(json.dumps(info, indent=2))
    print(json.dumps(info))


def emt_fixture(d: Path) -> argparse.Namespace:
    """fcc Cu with ASE's EMT: volumes, displacements and forces; returns the qha args."""
    from ase.calculators.emt import EMT
    from pymatgen.core import Lattice
    from pymatgen.io.ase import AseAtomsAdaptor

    def emt(s: Structure):
        atoms = AseAtomsAdaptor.get_atoms(s)
        atoms.calc = EMT()
        return atoms

    cu = Structure(Lattice.cubic(3.59), ["Cu"] * 4, [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
    cu = cu.get_primitive_structure()
    cells = [(0.0, cu)]
    for e in strains(0.02, 6):
        s = cu.copy()
        s.apply_strain(e)
        cells.append((e, s))
    write_volumes([(e, s, emt(s).get_potential_energy()) for e, s in cells], d / "volumes.json")
    (d / "disp").mkdir()
    (d / "disp" / "v99_d000.json").write_text("{}")  # left by an earlier run
    displacements(argparse.Namespace(volumes=d / "volumes.json", min_length=7.0, prefer_90_degrees=False,
                                     out=d / "disp", setup=d / "setup.json"))
    for f in sorted((d / "disp").glob("*.json")):
        label, disp = f.stem.split("_")
        (d / "statics" / f.stem).mkdir(parents=True)
        dumpfn({"volume": label, "index": int(disp[1:]),
                "forces": emt(Structure.from_file(f)).get_forces().tolist()}, d / "statics" / f.stem / "forces.json")
    phonons(argparse.Namespace(volumes=d / "volumes.json", setup=d / "setup.json", statics=d / "statics",
                               out=d / "runs", table=d / "phonon_volumes.csv"))
    return argparse.Namespace(volumes=d / "volumes.json", phonons=d / "runs", ff="EMT", eos="vinet", pressure=0.0,
                              ignore_imaginary=False, out=d / "qha", table=d / "qha.csv",
                              summary=d / "summary.json")


def selftest() -> None:
    """Volumes -> displacements -> phonons -> QHA on Cu/EMT; no force field needed."""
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
    eps = strains(0.05, 5)
    assert len(eps) == 5 and not np.any(np.abs(eps) < 1e-15) and abs(eps[0] + 0.05) < 1e-12, eps
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        qha(emt_fixture(d))
        vols = loadfn(d / "volumes.json")
        assert [r["label"] for r in vols] == [f"v{i:02d}" for i in range(7)], vols
        assert sum(r["equilibrium"] for r in vols) == 1 and vols[3]["equilibrium"], [r["strain"] for r in vols]
        assert len(list((d / "disp").glob("v03_d*.json"))) == loadfn(d / "setup.json")["n_displacements"]["v03"]
        info = json.loads((d / "summary.json").read_text())
        assert len(info["volumes_in_fit"]) == 7 and not list((d / "disp").glob("v99*")), info
        assert all(r["F_vib_300K_kJ_mol"] for r in csv.DictReader((d / "phonon_volumes.csv").open()))
        assert info["alphaV_1e-6_per_K_300K"] > 0 and info["B_GPa_300K"] < info["B_GPa_0K"], info
        # Zero-point motion softens B slightly below the static-lattice value.
        assert 0.9 < info["B_GPa_0K"] / info["B_static_GPa"] < 1.0, info
        rows = list(csv.DictReader((d / "qha.csv").open()))
        v = [float(r["V_A3_per_fu"]) for r in rows]
        assert all(b >= a for a, b in zip(v, v[1:])) and len(rows) > 50, (len(rows), v[:3])
        assert all(np.isfinite(float(r["B_GPa"])) for r in rows)
        assert (d / "qha" / "qha_doc.json").exists() and (d / "runs" / "v00" / "phonopy.yaml").exists()
        # A wrong index set must stop the phonon step.
        dumpfn({"volume": "v00", "index": 9, "forces": []}, d / "statics" / "v00_d000" / "forces.json")
        try:
            load_forces(d / "statics", "v00", 1)
        except ValueError:
            pass
        else:
            raise AssertionError("load_forces accepted a broken index set")
    print("qha.py selftest: OK")


def main() -> None:
    if "--selftest" in sys.argv:
        selftest()
        return
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("relax")
    r.add_argument("--structure", type=Path, required=True)
    r.add_argument("--ff", required=True)
    r.add_argument("--out", type=Path, required=True)
    v = sub.add_parser("volumes")
    v.add_argument("--structure", type=Path, required=True)
    v.add_argument("--ff", required=True)
    v.add_argument("--max-strain", type=float, default=0.05)
    v.add_argument("--frames", type=lambda x: int(float(x)), default=6)  # number params may arrive as "6.0"
    v.add_argument("--out", type=Path, required=True)
    g = sub.add_parser("displacements")
    g.add_argument("--volumes", type=Path, required=True)
    g.add_argument("--min-length", type=float, default=10.0)
    g.add_argument("--prefer-90-degrees", type=as_bool, default=False)
    g.add_argument("--out", type=Path, required=True)
    g.add_argument("--setup", type=Path, required=True)
    t = sub.add_parser("static")
    t.add_argument("--structure", type=Path, required=True)
    t.add_argument("--ff", required=True)
    t.add_argument("--out", type=Path, required=True)
    h = sub.add_parser("phonons")
    h.add_argument("--volumes", type=Path, required=True)
    h.add_argument("--setup", type=Path, required=True)
    h.add_argument("--statics", type=Path, required=True)
    h.add_argument("--out", type=Path, required=True)
    h.add_argument("--table", type=Path, required=True)
    q = sub.add_parser("qha")
    q.add_argument("--volumes", type=Path, required=True)
    q.add_argument("--phonons", type=Path, required=True)
    q.add_argument("--ff", required=True)
    q.add_argument("--eos", choices=["vinet", "birch_murnaghan", "murnaghan"], default="vinet")
    q.add_argument("--pressure", type=float, default=0.0)
    q.add_argument("--ignore-imaginary", type=as_bool, default=False)
    q.add_argument("--out", type=Path, required=True)
    q.add_argument("--table", type=Path, required=True)
    q.add_argument("--summary", type=Path, required=True)
    a = p.parse_args()
    {"relax": relax, "volumes": volumes, "displacements": displacements, "static": static,
     "phonons": phonons, "qha": qha}[a.cmd](a)


if __name__ == "__main__":
    main()

"""W-63 Grüneisen steps: relax, volumes, static per displacement, postprocess, gruneisen.

Each step calls atomate2 jobs in-process through `.original` (no jobflow
store, no run folder), as in atomate2's GruneisenMaker
(atomate2/common/flows/gruneisen.py). Structures move as pymatgen JSON.

Usage:
    gruneisen.py relax --structure in.cif --ff MACE-MP-0 --fmax 1e-5 --out relaxed.json
    gruneisen.py volumes --structure relaxed.json --ff MACE-MP-0 --fmax 1e-5 --perc-vol 0.01
        --min-length 10 --prefer-90-degrees false --displacement 0.01 --out supercells/ --setup setup.json
    gruneisen.py static --structure supercells/ground_d000.json --ff MACE-MP-0 --out statics/ground_d000/
    gruneisen.py postprocess --setup setup.json --statics statics/ --out phonopy/
    gruneisen.py gruneisen --setup setup.json --phonopy phonopy/ --mesh 7000 --ff MACE-MP-0
        --out gruneisen/ --volumes volumes.csv --modes modes.csv --summary summary.json
    gruneisen.py --selftest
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

LABELS = ("ground", "plus", "minus")
# GruneisenMaker / PhononMaker defaults (atomate2 0.1.8) that this workflow keeps fixed.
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


def converged(doc, maker):
    """ForceFieldRelaxMaker returns normally when it runs out of steps; stop instead."""
    if not doc.is_force_converged:
        raise SystemExit(f"relax did not reach fmax={maker.relax_kwargs.get('fmax', 0.1)} in {maker.steps} steps")
    return doc


def relax(a: argparse.Namespace) -> None:
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker

    rm = ForceFieldRelaxMaker(force_field_name=a.ff, relax_kwargs={"fmax": a.fmax})
    doc = converged(rm.make.original(rm, read_structure(a.structure)), rm)
    s = doc.output.structure
    s.properties["energy_eV"] = float(doc.output.energy)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    s.to(filename=str(a.out))
    print(f"relaxed {s.formula} a,b,c={tuple(round(x, 4) for x in s.lattice.abc)} "
          f"V={s.volume:.3f} E={doc.output.energy:.5f} eV ({len(doc.output.ionic_steps)} steps)")


def write_displacements(cells: dict, energies: dict, a: argparse.Namespace) -> None:
    """Symmetry check, one supercell matrix for all volumes, flat folder of displaced cells."""
    from atomate2.common.jobs.phonons import generate_phonon_displacements, get_supercell_size
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    groups = {k: SpacegroupAnalyzer(s, symprec=FIXED["symprec"]).get_space_group_number() for k, s in cells.items()}
    # run_phonon_jobs stops the flow when the volumes do not share a space group.
    if len(set(groups.values())) != 1:
        raise ValueError(f"space groups differ between volumes {groups}; the fixed-volume relaxes broke symmetry")
    matrix = np.asarray(get_supercell_size.original(cells["ground"], a.min_length, None, a.prefer_90_degrees)).tolist()
    setup = {"supercell_matrix": matrix, "displacement": a.displacement, **FIXED}
    # The map takes every file here as an item: drop files left by an earlier run.
    shutil.rmtree(a.out, ignore_errors=True)
    a.out.mkdir(parents=True)
    counts = {}
    for label, s in cells.items():
        disp = generate_phonon_displacements.original(s, **setup)
        counts[label] = len(disp)
        for i, c in enumerate(disp):
            # Slot names stop at the first dot: <label>_d<index>.
            c.to(filename=str(a.out / f"{label}_d{i:03d}.json"))
    a.setup.parent.mkdir(parents=True, exist_ok=True)
    dumpfn({"settings": setup, "structures": cells, "energies": energies, "space_group": groups["ground"],
            "n_displacements": counts, "n_supercell_atoms": len(cells["ground"]) * round(abs(np.linalg.det(matrix))),
            "perc_vol": a.perc_vol}, a.setup)
    print(f"space group {groups['ground']}, supercell {matrix}, displacements {counts}")


def volumes(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.gruneisen import shrink_expand_structure
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker

    ground = Structure.from_file(a.structure)
    scaled = shrink_expand_structure.original(ground, a.perc_vol).output
    rm = ForceFieldRelaxMaker(force_field_name=a.ff, relax_kwargs={"fmax": a.fmax}, relax_cell=False)
    cells, energies = {"ground": ground}, {"ground": ground.properties.get("energy_eV")}
    for label in ("plus", "minus"):
        doc = converged(rm.make.original(rm, scaled[label]), rm)
        cells[label], energies[label] = doc.output.structure, float(doc.output.energy)
        print(f"{label}: V={doc.output.structure.volume:.3f} E={doc.output.energy:.5f} eV")
    for s in cells.values():
        s.properties.pop("energy_eV", None)
    write_displacements(cells, energies, a)


def static(a: argparse.Namespace) -> None:
    import torch
    from atomate2.forcefields.jobs import ForceFieldStaticMaker

    label, index = a.structure.name.split(".")[0].split("_d")
    maker = ForceFieldStaticMaker(force_field_name=a.ff)
    doc = maker.make.original(maker, Structure.from_file(a.structure))
    a.out.mkdir(parents=True, exist_ok=True)
    dumpfn({"label": label, "index": int(index), "forces": doc.output.forces, "energy": doc.output.energy},
           a.out / "forces.json")
    print(f"{label} displacement {int(index)}: E={doc.output.energy:.5f} eV "
          f"max|F|={np.abs(doc.output.forces).max():.4f} eV/A torch_threads={torch.get_num_threads()}")


def load_forces(statics: Path, counts: dict) -> dict:
    """Forces per volume in phonopy order; fails unless each volume has exactly indices 0..n-1."""
    rows = [loadfn(p) for p in statics.glob("*/forces.json")]
    out = {}
    for label, n in counts.items():
        mine = sorted((r for r in rows if r["label"] == label), key=lambda r: r["index"])
        got = [r["index"] for r in mine]
        if got != list(range(n)):
            raise ValueError(f"{label}: expected displacements 0..{n - 1}, got {got}")
        out[label] = [r["forces"] for r in mine]
    return out


def postprocess(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.phonons import generate_frequencies_eigenvectors

    setup = loadfn(a.setup)
    forces = load_forces(a.statics, setup["n_displacements"])
    cwd = Path.cwd()
    for label in LABELS:
        n = len(forces[label])
        d = (a.out / label).resolve()
        d.mkdir(parents=True, exist_ok=True)
        os.chdir(d)  # phonopy and band/DOS files are written to the cwd
        try:
            doc = generate_frequencies_eigenvectors.original(
                structure=setup["structures"][label],
                displacement_data={"forces": forces[label], "dirs": [None] * n, "uuids": [str(i) for i in range(n)]},
                total_dft_energy=None,  # GruneisenMaker's phonon maker has no static_energy_maker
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
                store_force_constants=True,  # compute_gruneisen_param loads the force constants
                # File names set by run_phonon_jobs (common/jobs/gruneisen.py).
                filename_phonopy_yaml=f"{label}_phonopy.yaml",
                filename_band_yaml=f"{label}_phonon_band_structure.yaml",
                filename_dos_yaml=f"{label}_phonon_dos.yaml",
                filename_bs=f"{label}_phonon_band_structure.pdf",
                filename_dos=f"{label}_phonon_dos.pdf",
                **setup["settings"],
            )
            dumpfn(doc, "phonon_doc.json")
        finally:
            os.chdir(cwd)
        bands = np.asarray(doc.phonon_bandstructure.bands)
        print(f"{label}: {n} displacements, imaginary={bool(doc.has_imaginary_modes)} "
              f"freq {bands.min():.3f}..{bands.max():.3f} THz")


def gruneisen(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.gruneisen import compute_gruneisen_param

    setup = loadfn(a.setup)
    phonopy = a.phonopy.resolve()
    docs = {k: loadfn(phonopy / k / "phonon_doc.json") for k in LABELS}
    imaginary = {k: bool(d.has_imaginary_modes) for k, d in docs.items()}
    outs = [p.resolve() for p in (a.volumes, a.modes, a.summary)]
    a.out.mkdir(parents=True, exist_ok=True)
    cwd = Path.cwd()
    os.chdir(a.out)  # gruneisen yaml and PDF plots are written to the cwd
    try:
        doc = compute_gruneisen_param.original(
            code=setup["settings"]["code"],
            phonopy_yaml_paths_dict={k: str(phonopy / k) for k in LABELS},
            phonon_imaginary_modes_info=imaginary,
            kpath_scheme=setup["settings"]["kpath_scheme"],
            symprec=setup["settings"]["symprec"],
            mesh=a.mesh,
            structure=setup["structures"]["ground"],
        )
        dumpfn(doc, "gruneisen_doc.json")
    finally:
        os.chdir(cwd)
    volumes_csv, modes_csv, summary = outs
    for p in outs:
        p.parent.mkdir(parents=True, exist_ok=True)

    with volumes_csv.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["volume", "volume_A3", "energy_eV", "n_displacements", "imaginary_modes",
                    "min_frequency_THz", "max_frequency_THz"])
        for k in LABELS:
            b = np.asarray(docs[k].phonon_bandstructure.bands)
            e = setup["energies"][k]
            w.writerow([k, round(setup["structures"][k].volume, 4), None if e is None else round(e, 6),
                        setup["n_displacements"][k], imaginary[k], round(float(b.min()), 4), round(float(b.max()), 4)])

    gp = doc.gruneisen_parameter
    freqs, gammas = np.asarray(gp.frequencies).T, np.asarray(gp.gruneisen).T  # pymatgen stores (band, q)
    # Acoustic modes at q = Γ have ω ≈ 0, so their γ is 0/0 noise: leave it out.
    gamma_pt = np.all(np.isclose(np.asarray(gp.qpoints), 0), axis=1)[:, None] & (np.abs(freqs) < 0.1)
    with modes_csv.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["qx", "qy", "qz", "multiplicity", "band", "frequency_THz", "gamma"])
        for q, m, fq, gq, skip in zip(gp.qpoints, gp.multiplicities, freqs, gammas, gamma_pt, strict=True):
            for j, (f, g) in enumerate(zip(fq, gq, strict=True)):
                w.writerow([*(round(float(x), 5) for x in q), int(m), j, round(float(f), 5),
                            "" if skip[j] else round(float(g), 5)])
    kept = gammas[~gamma_pt]

    s = setup["structures"]["ground"]
    dp = doc.derived_properties
    info = {
        "formula": s.composition.reduced_formula,
        "force_field": a.ff,
        "space_group": setup["space_group"],
        "volume_A3": round(s.volume, 4),
        "perc_vol": setup["perc_vol"],
        "supercell_matrix": setup["settings"]["supercell_matrix"],
        "supercell_atoms": setup["n_supercell_atoms"],
        "mesh_kppa": a.mesh,
        "n_qpoints": len(gp.qpoints),
        "imaginary_modes": imaginary,
        # Signed C_v-weighted mean; average_gruneisen is pymatgen's RMS value at the acoustic Debye temperature.
        "mean_gruneisen_300K": round(float(gp.average_gruneisen(t=300, squared=False)), 4),
        "average_gruneisen": None if dp.average_gruneisen is None else round(dp.average_gruneisen, 4),
        "thermal_conductivity_slack_W_mK": (None if dp.thermal_conductivity_slack is None
                                            else round(dp.thermal_conductivity_slack, 4)),
        "acoustic_debye_temp_K": round(float(gp.acoustic_debye_temp), 2),
        "gamma_min": round(float(kept.min()), 4),
        "gamma_max": round(float(kept.max()), 4),
    }
    summary.write_text(json.dumps(info, indent=2))
    print(json.dumps(info))


def emt_fixture(d: Path) -> argparse.Namespace:
    """Volumes -> EMT forces -> postprocess on fcc Cu; returns gruneisen args."""
    from ase.calculators.emt import EMT
    from pymatgen.core import Lattice
    from pymatgen.io.ase import AseAtomsAdaptor

    cu = Structure(Lattice.cubic(3.59), ["Cu"] * 4, [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
    cu = cu.get_primitive_structure()
    cells = {"ground": cu}
    for label, f in (("plus", 1.01), ("minus", 0.99)):
        cells[label] = cu.copy()
        cells[label].scale_lattice(cu.volume * f)  # Cu has no free coordinates: no relax needed
    a = argparse.Namespace(min_length=7.0, prefer_90_degrees=False, displacement=0.01, perc_vol=0.01,
                           out=d / "supercells", setup=d / "setup.json")
    (d / "supercells").mkdir()
    (d / "supercells" / "ground_d999.json").write_text("{}")  # left by an earlier run
    write_displacements(cells, dict.fromkeys(LABELS), a)
    for f in sorted((d / "supercells").glob("*.json")):
        label, index = f.stem.split("_d")
        atoms = AseAtomsAdaptor.get_atoms(Structure.from_file(f))
        atoms.calc = EMT()
        (d / "statics" / f.stem).mkdir(parents=True)
        dumpfn({"label": label, "index": int(index), "forces": atoms.get_forces().tolist()},
               d / "statics" / f.stem / "forces.json")
    postprocess(argparse.Namespace(setup=d / "setup.json", statics=d / "statics", out=d / "phonopy"))
    # An odd mesh (11x11x11 here) contains q = Γ, where the acoustic γ are 0/0.
    return argparse.Namespace(setup=d / "setup.json", phonopy=d / "phonopy", mesh=1331, ff="EMT",
                              out=d / "gruneisen", volumes=d / "volumes.csv", modes=d / "modes.csv",
                              summary=d / "summary.json")


def selftest() -> None:
    """The full chain after the force field on Cu/EMT, plus the two guards."""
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
        gruneisen(emt_fixture(d))
        info = json.loads((d / "summary.json").read_text())
        # EMT Cu gave 2.19 when this test was written.
        assert info["average_gruneisen"] is not None and 1.0 < info["average_gruneisen"] < 4.0, info
        assert not any(info["imaginary_modes"].values()), info
        assert 0 < info["gamma_min"] <= info["mean_gruneisen_300K"] <= info["gamma_max"] < 4, info
        modes = list(csv.DictReader((d / "modes.csv").open()))
        assert sum(r["gamma"] == "" for r in modes) == 3, "the three acoustic modes at Γ"
        try:
            converged(argparse.Namespace(is_force_converged=False),
                      argparse.Namespace(relax_kwargs={"fmax": 1e-5}, steps=500))
            raise AssertionError("unconverged relax accepted")
        except SystemExit as e:
            assert "fmax=1e-05 in 500 steps" in str(e), e
        assert (d / "phonopy" / "plus" / "plus_phonopy.yaml").exists()
        assert (d / "gruneisen" / "gruneisen_doc.json").exists()
        rows = list(csv.DictReader((d / "volumes.csv").open()))
        vols = {r["volume"]: float(r["volume_A3"]) for r in rows}
        assert vols["minus"] < vols["ground"] < vols["plus"], vols
        assert len(modes) == 3 * info["n_qpoints"]
        # A missing displacement must stop the postprocess.
        counts = loadfn(d / "setup.json")["n_displacements"]
        try:
            load_forces(d / "statics", {**counts, "plus": counts["plus"] + 1})
        except ValueError:
            pass
        else:
            raise AssertionError("load_forces accepted a missing displacement")
        # Volumes with different space groups must stop before any displacement.
        cu = loadfn(d / "setup.json")["structures"]["ground"]
        bent = cu.copy()
        bent.apply_strain([0.03, 0, 0])
        try:
            write_displacements({"ground": cu, "plus": bent, "minus": cu}, dict.fromkeys(LABELS),
                                argparse.Namespace(min_length=7.0, prefer_90_degrees=False, displacement=0.01,
                                                   perc_vol=0.01, out=d / "x", setup=d / "x.json"))
        except ValueError:
            assert not (d / "x").exists()
        else:
            raise AssertionError("write_displacements accepted mixed space groups")
    print(f"gruneisen.py selftest: OK (Cu/EMT mean gamma {info['mean_gruneisen_300K']}, RMS {info['average_gruneisen']})")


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
    v = sub.add_parser("volumes")
    v.add_argument("--structure", type=Path, required=True)
    v.add_argument("--ff", required=True)
    v.add_argument("--fmax", type=float, default=1e-5)
    v.add_argument("--perc-vol", type=float, default=0.01)
    v.add_argument("--min-length", type=float, default=10.0)
    v.add_argument("--prefer-90-degrees", type=lambda x: x.lower() == "true", default=False)
    v.add_argument("--displacement", type=float, default=0.01)
    v.add_argument("--out", type=Path, required=True)
    v.add_argument("--setup", type=Path, required=True)
    t = sub.add_parser("static")
    t.add_argument("--structure", type=Path, required=True)
    t.add_argument("--ff", required=True)
    t.add_argument("--out", type=Path, required=True)
    q = sub.add_parser("postprocess")
    q.add_argument("--setup", type=Path, required=True)
    q.add_argument("--statics", type=Path, required=True)
    q.add_argument("--out", type=Path, required=True)
    g = sub.add_parser("gruneisen")
    g.add_argument("--setup", type=Path, required=True)
    g.add_argument("--phonopy", type=Path, required=True)
    g.add_argument("--mesh", type=float, default=7000)
    g.add_argument("--ff", required=True)
    g.add_argument("--out", type=Path, required=True)
    g.add_argument("--volumes", type=Path, required=True)
    g.add_argument("--modes", type=Path, required=True)
    g.add_argument("--summary", type=Path, required=True)
    a = p.parse_args()
    {"relax": relax, "volumes": volumes, "static": static, "postprocess": postprocess,
     "gruneisen": gruneisen}[a.cmd](a)


if __name__ == "__main__":
    main()

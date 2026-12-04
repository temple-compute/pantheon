"""Relax and stability screen steps: references, relax, hull.

Each relax and static is one atomate2 job called in-process through
`.original` (no jobflow store). Structures move between tasks as pymatgen JSON.

Usage:
    screen.py references --refs DIR --library DIR --ff NAME --fmax F --steps N --out-refs FILE --out-library DIR
    screen.py relax --structure FILE --ff NAME --fmax F --steps N --out DIR
    screen.py hull --refs FILE --relaxed DIR --out-csv FILE --out-json FILE
    screen.py --selftest
"""

import argparse
import csv
import json
import re
import shutil
import sys
import tempfile
import warnings
from pathlib import Path
from types import SimpleNamespace

from monty.serialization import dumpfn, loadfn
from pymatgen.core import Composition, Lattice, Structure

warnings.filterwarnings("ignore", category=UserWarning)

COLUMNS = ["name", "source", "formula", "n_atoms", "spg_initial", "spg_final", "volume_change_pct",
           "n_steps", "converged", "energy_per_atom_eV", "e_form_eV_atom", "e_above_hull_eV_atom", "on_hull"]


def spg(s: Structure) -> str:
    try:
        return s.get_space_group_info(symprec=0.1)[0]
    except Exception:  # spglib can fail on odd cells; the screen still runs
        return "?"


def record(name: str, initial: Structure, relax_doc, static_doc) -> dict:
    final = static_doc.output.structure
    return {
        "name": name,
        "formula": final.composition.formula,
        "n_atoms": len(final),
        "energy_eV": float(static_doc.output.energy),
        "energy_per_atom_eV": float(static_doc.output.energy) / len(final),
        "volume_initial": initial.volume,
        "volume_final": final.volume,
        "spg_initial": spg(initial),
        "spg_final": spg(final),
        "n_steps": relax_doc.output.n_steps,
        "converged": relax_doc.is_force_converged,
        "structure": final,
    }


def relax_static(name: str, s: Structure, ff: str, fmax: float, steps: int) -> dict:
    """ForceFieldRelaxMaker (cell relax) then ForceFieldStaticMaker on the result."""
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker, ForceFieldStaticMaker

    rm = ForceFieldRelaxMaker(force_field_name=ff, steps=steps, relax_kwargs={"fmax": fmax})
    r = rm.make.original(rm, s)
    sm = ForceFieldStaticMaker(force_field_name=ff)
    st = sm.make.original(sm, r.output.structure)
    rec = record(name, s, r, st)
    print(f"{name} {rec['formula']} E/atom={rec['energy_per_atom_eV']:.5f} eV "
          f"steps={rec['n_steps']} converged={rec['converged']} {rec['spg_initial']}->{rec['spg_final']}")
    return rec


def read_folder(folder: Path) -> dict[str, Structure]:
    """Every non-hidden file in folder as a structure, keyed by a map-safe name."""
    out = {}
    for p in sorted(folder.iterdir()):
        if p.name.startswith(".") or not p.is_file():
            continue
        try:
            s = Structure.from_file(p)
        except Exception as e:
            raise SystemExit(f"cannot read {p.name} as a structure: {e}") from e
        # Map slot names stop at the first dot and allow [A-Za-z0-9._-].
        name = re.sub(r"[^A-Za-z0-9_-]", "-", p.name.split(".")[0]) or "s"
        if name in out:
            raise SystemExit(f"two files map to the name {name!r}; rename one")
        out[name] = s
    if not out:
        raise SystemExit(f"no structures in {folder}")
    return out


def check_elements(library: dict[str, Structure], refs: dict[str, Structure]) -> None:
    have = {el.symbol for s in refs.values() for el in s.composition.elements
            if len(s.composition.elements) == 1}
    need = {el.symbol for s in library.values() for el in s.composition.elements}
    if missing := sorted(need - have):
        raise SystemExit(f"no elemental reference for {', '.join(missing)}; add one per element to the references folder")


def stage(library: dict[str, Structure], out: Path) -> None:
    # The map takes every file here as an item: drop files left by an earlier run.
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    for name, s in library.items():
        s.to(filename=str(out / f"{name}.json"))
    print(f"staged {len(library)} structures")


def check_refs(recs: list[dict]) -> None:
    """Every formation energy depends on the references, so they must converge."""
    if bad := [r["name"] for r in recs if not r["converged"]]:
        raise SystemExit(f"reference relax did not converge: {', '.join(bad)}; raise steps or fmax")


def references(a: argparse.Namespace) -> None:
    library, refs = read_folder(a.library), read_folder(a.refs)
    check_elements(library, refs)
    if both := sorted(set(library) & set(refs)):
        raise SystemExit(f"names used in both folders: {', '.join(both)}; rename one")
    stage(library, a.out_library)
    # Runs before the map, so the force field weights download once.
    recs = [relax_static(n, s, a.ff, a.fmax, a.steps) for n, s in refs.items()]
    check_refs(recs)
    a.out_refs.parent.mkdir(parents=True, exist_ok=True)
    dumpfn(recs, a.out_refs)


def relax(a: argparse.Namespace) -> None:
    name = a.structure.name.split(".")[0]
    rec = relax_static(name, Structure.from_file(a.structure), a.ff, a.fmax, a.steps)
    a.out.mkdir(parents=True, exist_ok=True)
    dumpfn(rec, a.out / "result.json")
    rec["structure"].to(filename=str(a.out / f"{name}.cif"))


def hull(a: argparse.Namespace) -> None:
    from pymatgen.analysis.phase_diagram import PhaseDiagram
    from pymatgen.entries.computed_entries import ComputedEntry

    recs = [dict(r, source="reference") for r in loadfn(a.refs)]
    recs += [dict(loadfn(p), source="library") for p in sorted(a.relaxed.glob("*/result.json"))]
    entries = [ComputedEntry(Composition(r["formula"]), r["energy_eV"], entry_id=r["name"]) for r in recs]
    # Unconverged relaxes stay in the table, flagged, but not in the hull.
    pd = PhaseDiagram([e for r, e in zip(recs, entries, strict=True) if r["converged"]])
    stable = {e.entry_id for e in pd.stable_entries}
    els = sorted(el.symbol for el in pd.elements)
    rows, points = [], []
    for r, e in zip(recs, entries, strict=True):
        if not r["converged"]:
            ef = eh = None
        else:
            ef, eh = pd.get_form_energy_per_atom(e), pd.get_e_above_hull(e)
        rows.append({
            "name": r["name"], "source": r["source"], "formula": Composition(r["formula"]).reduced_formula,
            "n_atoms": r["n_atoms"], "spg_initial": r["spg_initial"], "spg_final": r["spg_final"],
            "volume_change_pct": round(100 * (r["volume_final"] / r["volume_initial"] - 1), 2),
            "n_steps": r["n_steps"], "converged": r["converged"],
            "energy_per_atom_eV": round(r["energy_per_atom_eV"], 5),
            "e_form_eV_atom": "" if ef is None else round(ef, 5),
            "e_above_hull_eV_atom": "" if eh is None else round(eh, 5), "on_hull": e.entry_id in stable,
        })
        if len(els) == 2 and eh is not None:
            points.append({"name": r["name"], "x": e.composition.get_atomic_fraction(els[1]),
                           "e_form": ef, "e_above_hull": eh, "on_hull": e.entry_id in stable})
    rows.sort(key=lambda r: (r["e_above_hull_eV_atom"] == "", r["e_above_hull_eV_atom"] or 0,
                             r["source"] != "library", r["name"]))
    a.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with a.out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        w.writerows(rows)
    lib = [r for r in rows if r["source"] == "library"]
    summary = {
        "elements": els,
        "n_library": len(lib),
        "n_on_hull": sum(r["on_hull"] for r in lib),
        "stable": [f"{r['name']} ({r['formula']})" for r in lib if r["on_hull"]],
        "unconverged": [r["name"] for r in lib if not r["converged"]],
        "points": points,
        "hull": sorted(([p["x"], p["e_form"]] for p in points if p["on_hull"]), key=lambda p: p[0]),
    }
    a.out_json.write_text(json.dumps(summary, indent=2))
    print(json.dumps({k: summary[k] for k in ("elements", "n_library", "n_on_hull", "stable", "unconverged")}))
    for r in rows:
        print(f"{r['name']:<14} {r['formula']:<8} Ef={r['e_form_eV_atom']} Ehull={r['e_above_hull_eV_atom']}")


def selftest() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        # Staging: names, element check.
        (d / "lib").mkdir()
        (d / "ref").mkdir()
        Structure(Lattice.cubic(3), ["Al", "Ni"], [[0, 0, 0], [.5, .5, .5]]).to(filename=str(d / "lib/Al0.5Ni.cif"))
        Structure(Lattice.cubic(4), ["Al"], [[0, 0, 0]]).to(filename=str(d / "ref/Al.cif"))
        lib, refs = read_folder(d / "lib"), read_folder(d / "ref")
        assert list(lib) == ["Al0"], lib
        (d / "staged").mkdir()
        (d / "staged" / "old.json").write_text("{}")  # left by an earlier run
        stage(lib, d / "staged")
        assert sorted(p.name for p in (d / "staged").iterdir()) == ["Al0.json"]
        try:
            check_refs([{"name": "Al", "converged": False}])
            raise AssertionError("unconverged reference accepted")
        except SystemExit as e:
            assert "Al" in str(e), e
        try:
            check_elements(lib, refs)
            raise AssertionError("missing Ni reference not caught")
        except SystemExit as e:
            assert "Ni" in str(e), e
        # Record schema from fake maker docs.
        s = Structure(Lattice.cubic(2.9), ["Al", "Ni"], [[0, 0, 0], [.5, .5, .5]])
        out = lambda st, e: SimpleNamespace(output=SimpleNamespace(structure=st, energy=e, n_steps=7), is_force_converged=True)  # noqa: E731
        rec = record("AlNi_B2", s, out(s, -9.0), out(s, -10.0))
        assert rec["energy_per_atom_eV"] == -5.0 and rec["spg_final"] == "Pm-3m" and rec["n_steps"] == 7, rec
        # Hull on synthetic energies: A at -1, B at -2 eV/atom.
        # AB at -1.8 is on the hull (Ef -0.3); AB polymorph at -1.7 sits 0.1 above;
        # A3B at -1.25 (Ef 0) sits 0.15 above the A-AB tie line.
        def rec_(name, formula, epa, ok=True):
            n = Composition(formula).num_atoms
            return {"name": name, "formula": formula, "n_atoms": n, "energy_eV": epa * n, "energy_per_atom_eV": epa,
                    "volume_initial": 10.0, "volume_final": 11.0, "spg_initial": "x", "spg_final": "x",
                    "n_steps": 1, "converged": ok}
        dumpfn([rec_("A", "Li1", -1.0), rec_("B", "Na1", -2.0)], d / "refs.json")
        # AB_x did not converge; its -2.5 eV/atom would sit below the hull.
        for name, f, epa, ok in [("AB_a", "Li1 Na1", -1.8, True), ("AB_b", "Li2 Na2", -1.7, True),
                                 ("A3B", "Li3 Na1", -1.25, True), ("AB_x", "Li1 Na1", -2.5, False)]:
            (d / "relaxed" / name).mkdir(parents=True)
            dumpfn(rec_(name, f, epa, ok), d / "relaxed" / name / "result.json")
        hull(argparse.Namespace(refs=d / "refs.json", relaxed=d / "relaxed", out_csv=d / "s.csv", out_json=d / "h.json"))
        rows = {r["name"]: r for r in csv.DictReader((d / "s.csv").open())}
        assert abs(float(rows["AB_a"]["e_form_eV_atom"]) + 0.3) < 1e-6 and rows["AB_a"]["on_hull"] == "True", rows["AB_a"]
        assert abs(float(rows["AB_b"]["e_above_hull_eV_atom"]) - 0.1) < 1e-6, rows["AB_b"]
        assert abs(float(rows["A3B"]["e_above_hull_eV_atom"]) - 0.15) < 1e-6, rows["A3B"]
        assert abs(float(rows["AB_a"]["volume_change_pct"]) - 10.0) < 1e-6
        assert rows["AB_x"]["e_above_hull_eV_atom"] == "" and rows["AB_x"]["on_hull"] == "False", rows["AB_x"]
        h = json.loads((d / "h.json").read_text())
        assert h["n_library"] == 4 and h["n_on_hull"] == 1 and len(h["hull"]) == 3, h
        assert h["unconverged"] == ["AB_x"] and len(h["points"]) == 5, h
    print("screen.py selftest: OK")


def main() -> None:
    if "--selftest" in sys.argv:
        selftest()
        return
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    for cmd in ("references", "relax"):
        c = sub.add_parser(cmd)
        c.add_argument("--ff", required=True)
        c.add_argument("--fmax", type=float, default=0.1)
        c.add_argument("--steps", type=lambda v: int(float(v)), default=500)
    r = sub.choices["references"]
    r.add_argument("--refs", type=Path, required=True)
    r.add_argument("--library", type=Path, required=True)
    r.add_argument("--out-refs", type=Path, required=True)
    r.add_argument("--out-library", type=Path, required=True)
    x = sub.choices["relax"]
    x.add_argument("--structure", type=Path, required=True)
    x.add_argument("--out", type=Path, required=True)
    h = sub.add_parser("hull")
    h.add_argument("--refs", type=Path, required=True)
    h.add_argument("--relaxed", type=Path, required=True)
    h.add_argument("--out-csv", type=Path, required=True)
    h.add_argument("--out-json", type=Path, required=True)
    a = p.parse_args()
    {"references": references, "relax": relax, "hull": hull}[a.cmd](a)


if __name__ == "__main__":
    main()

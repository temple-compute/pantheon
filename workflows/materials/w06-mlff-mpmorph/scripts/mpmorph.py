"""W-65 MPMorph steps: random packed cell, NVT MD per volume, P-V fit,
production MD and quench (port of atomate2 MPMorphMLFFMDMaker).

Each step calls atomate2 makers in-process through `.original` (no jobflow
store). Structures move between tasks as pymatgen JSON.

Usage:
    mpmorph.py pack --composition Si --atoms 32 --vol-per-atom 20 --strain 0.2 --ff MACE-MP-0 \
        --out-packed packed.json --out-grid volume_grid/ --out-setup grid.json
    mpmorph.py md --structure s0.json --ff MACE-MP-0 --temperature 3000 --steps 300 --out slot/
    mpmorph.py fit --runs eq_runs/ --packed packed.json --ff ... --temperature ... --steps ... \
        --out-structure equilibrium.json --out-fit pv_fit.json --out-points pv_points.csv --out-curve pv_curve.csv
    mpmorph.py production --structure equilibrium.json --ff ... --temperature ... --steps ... \
        --out-structure production.json --out-traj production.xyz --out-thermo thermo.csv --out-rdf rdf_liquid.csv
    mpmorph.py quench --structure production.json --ff ... --mode fast|slow --steps 1000 \
        --out-structure quenched.json --out-cif quenched.cif --out-summary quench.json --out-rdf rdf_quenched.csv
    mpmorph.py --selftest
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
from pymatgen.core import Lattice, Structure

warnings.filterwarnings("ignore", category=UserWarning)
# packmol ships as a wheel; python_script does not put the env's bin/ on PATH.
os.environ["PATH"] = os.path.dirname(sys.executable) + os.pathsep + os.environ.get("PATH", "")

MAX_EXTRA_MDS = 3  # coordinator cap; atomate2's EquilibriumVolumeMaker allows 20
TRAJ_EVERY = 10  # frames kept in the trajectory file and the liquid RDF
MAX_T_RATIO = 2.0  # second-half mean T above 2x target: the run heated up, not thermostatted
MAX_ABS_P_KBAR = 1e4  # 1 TPa; real MPMorph grid points are a few hundred kbar
MIN_DIST_A = 0.5  # no real bond is shorter (H2 is 0.74 A); shorter means fused atoms


def md_calc_kwargs(ff: str) -> dict:
    # float32 for MACE MD only (MACE's advice for MD; ~5x faster on CPU). Other FFs reject the key.
    return {"default_dtype": "float32"} if ff.startswith("MACE") else {}


def pressure_kbar(voigt) -> float:
    """Pressure in kbar from an ASE Voigt stress in eV/A^3 (atomate2's unit and sign)."""
    from atomate2.ase.schemas import convert_stress_from_voigt_to_symm

    return float(np.trace(convert_stress_from_voigt_to_symm(voigt)) / 3)


def check_md(rows: list[dict], final: Structure, target_t: float) -> None:
    """Stop on a blown-up MD instead of passing its pressure on."""
    half = rows[len(rows) // 2:]
    vals = np.array([[r["epot_eV"], r["temperature_K"], r["pressure_kbar"]] for r in rows], float)
    t_mean = float(np.mean([r["temperature_K"] for r in half]))
    p_mean = float(np.mean([r["pressure_kbar"] for r in half]))
    d = final.distance_matrix + np.eye(len(final)) * 1e9
    dmin = float(d.min())
    if (not np.isfinite(vals).all() or not t_mean <= MAX_T_RATIO * target_t  # `not <=` also catches NaN
            or abs(p_mean) > MAX_ABS_P_KBAR or dmin < MIN_DIST_A):
        print(f"MD blew up at V={final.volume:.1f} A^3: mean T {t_mean:.4g} K (target {target_t:g} K), "
              f"mean P {p_mean:.4g} kbar, min distance {dmin:.2f} A. "
              "Lower max_strain or temperature_K, or choose another force field.", file=sys.stderr)
        raise SystemExit(3)


def run_md(structure: Structure, ff: str, temperature, steps: int) -> tuple:
    """One ForceFieldMDMaker NVT run; returns (doc, trajectory, thermo rows, mean pressure over the second half)."""
    from atomate2.forcefields.md import ForceFieldMDMaker

    maker = ForceFieldMDMaker(force_field_name=ff, temperature=temperature, n_steps=steps,
                              calculator_kwargs=md_calc_kwargs(ff))
    doc = maker.make.original(maker, structure)
    traj = next(iter(doc.objects.values()))
    dt = maker.time_step  # None until run_ase picks 2 fs (0.5 fs with H)
    rows = []
    for i, fp in enumerate(traj.frame_properties):
        rows.append({"step": i, "time_ps": round(i * dt / 1000, 5), "epot_eV": fp["energy"],
                     "temperature_K": fp["temperature"], "pressure_kbar": pressure_kbar(fp["stress"])})
    check_md(rows, doc.output.structure, float(temperature))
    # Same unit and sign as the doc's own final stress.
    assert abs(rows[-1]["pressure_kbar"] - np.trace(doc.output.stress) / 3) < 1e-6
    half = rows[len(rows) // 2:]
    return doc, traj, rows, float(np.mean([r["pressure_kbar"] for r in half]))


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()} for r in rows)


def rdf(structures: list[Structure], nbins: int = 100) -> list[dict]:
    """g(r) averaged over frames, up to just under half the narrowest cell width."""
    from ase.geometry.rdf import get_rdf
    from pymatgen.io.ase import AseAtomsAdaptor

    m = structures[0].lattice.matrix
    widths = [abs(np.linalg.det(m)) / np.linalg.norm(np.cross(m[(i + 1) % 3], m[(i + 2) % 3])) for i in range(3)]
    rmax = 0.49 * min(widths)
    g, r = get_rdf([AseAtomsAdaptor.get_atoms(s) for s in structures], rmax, nbins)
    return [{"r_A": float(x), "g_r": float(y)} for x, y in zip(r, g, strict=True)]


def summary_md(structure: Structure, rows: list[dict], p_mean: float) -> dict:
    half = rows[len(rows) // 2:]
    return {"volume": structure.volume, "energy": rows[-1]["epot_eV"], "pressure": p_mean,
            "pressure_final": rows[-1]["pressure_kbar"], "n_steps": len(rows) - 1,
            "temperature_mean": float(np.mean([r["temperature_K"] for r in half])),
            "epot_mean": float(np.mean([r["epot_eV"] for r in half]))}


# --- steps ---------------------------------------------------------------------

def pack(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.eos import _apply_strain_to_structure
    from atomate2.common.jobs.mpmorph import get_random_packed_structure

    with tempfile.TemporaryDirectory() as tmp:
        s = get_random_packed_structure(a.composition, target_atoms=a.atoms, vol_per_atom_source=float(a.vol_per_atom),
                                        packmol_output_dir=tmp)
    s.to(filename=str(a.out_packed))
    # EquilibriumVolumeMaker: linear strains linspace(-s, s, n) applied as (1 + eps) * I.
    strains = np.linspace(-a.strain, a.strain, a.n_volumes)
    ts = _apply_strain_to_structure(s, [np.eye(3) * (1 + e) for e in strains])
    # The map takes every file here as an item: drop files left by an earlier run.
    shutil.rmtree(a.out_grid, ignore_errors=True)
    a.out_grid.mkdir(parents=True)
    for i, t in enumerate(ts):
        t.final_structure.to(filename=str(a.out_grid / f"s{i}.json"))  # no dots: slot name = s{i}
    setup = {"composition": s.composition.reduced_formula, "n_atoms": len(s), "volume": s.volume,
             "density_g_cm3": float(s.density), "linear_strains": strains.tolist()}
    if a.ff:
        # Warm-up: the first force-field use downloads weights once, before the map clones start.
        from atomate2.forcefields.jobs import ForceFieldStaticMaker

        maker = ForceFieldStaticMaker(force_field_name=a.ff)
        setup["static_energy_eV"] = maker.make.original(maker, s).output.energy
    dumpfn(setup, a.out_setup)
    print(json.dumps({k: v for k, v in setup.items() if k != "linear_strains"}))


def md(a: argparse.Namespace) -> None:
    import torch

    s = Structure.from_file(a.structure)
    _, _, rows, p = run_md(s, a.ff, a.temperature, a.steps)
    a.out.mkdir(parents=True, exist_ok=True)
    out = summary_md(s, rows, p)
    dumpfn(out, a.out / "md.json")
    write_csv(a.out / "thermo.csv", rows)
    print(f"md V={s.volume:.2f} P={p:.2f} kbar T={out['temperature_mean']:.0f} K torch_threads={torch.get_num_threads()}")


def pv_fit(points: list[dict]) -> dict:
    """atomate2's MPMorphPVPostProcess (Birch-Murnaghan p(V)) on the points' mean pressures."""
    from atomate2.common.jobs.eos import MPMorphPVPostProcess

    pp = MPMorphPVPostProcess()
    pp.fit({"relax": {"volume": [p["volume"] for p in points], "energy": [p["energy"] for p in points],
                      "pressure": [p["pressure"] for p in points]}})
    eos = pp.results["relax"]["EOS"]
    return {"V0": pp.results["V0"], "Vmin": pp.results["Vmin"], "Vmax": pp.results["Vmax"],
            "b0_kbar": eos.get("b0"), "b1": eos.get("b1"), "exception": eos.get("exception")}


def equilibrate(packed: Structure, points: list[dict], run_extra, step: float) -> tuple[dict, list[dict]]:
    """EquilibriumVolumeMaker.make recursion (common/flows/mpmorph.py:117-151), with a safer extension.

    V0 counts as bracketed only when the measured pressures change sign and the fitted V0 lies
    inside the sampled volumes. Otherwise one more MD runs one grid step (`step`, in linear
    strain of the packed cell) past the grid edge on the side the pressures point to, at most
    MAX_EXTRA_MDS times; atomate2 instead adds its 0.5 min_strain, which can reach 1/8 volume.
    """
    from atomate2.common.jobs.eos import _apply_strain_to_structure

    points = list(points)
    while True:
        res = pv_fit(points)
        extra = sum(p["source"] == "extra" for p in points)
        if res["V0"] is None:
            raise SystemExit(f"P-V fit failed: {res['exception']}")
        ps = [p["pressure"] for p in points]
        bracketed = bool(min(ps) < 0 < max(ps) and res["Vmin"] <= res["V0"] <= res["Vmax"])
        if bracketed:
            return {**res, "bracketed": True, "extra_mds": extra}, points
        if extra >= MAX_EXTRA_MDS:
            raise SystemExit(f"V0 not bracketed after {extra} extra MDs (pressures {min(ps):.1f} to {max(ps):.1f} kbar); "
                             "change vol_per_atom or max_strain")
        # Positive pressure (compression) everywhere: V0 is above the grid; negative: below.
        up = min(ps) > 0 if (min(ps) > 0 or max(ps) < 0) else res["V0"] > res["Vmax"]
        strains = [p["linear_strain"] for p in points]
        eps = max(strains) + step if up else min(strains) - step
        if 1 + eps < 0.3:
            raise SystemExit(f"extrapolated linear strain {eps:.3f} collapses the cell (V0={res['V0']:.1f} A^3)")
        s = _apply_strain_to_structure(packed, [np.eye(3) * (1 + eps)])[0].final_structure
        print(f"V0={res['V0']:.1f} not bracketed by [{res['Vmin']:.1f}, {res['Vmax']:.1f}] "
              f"(pressures {min(ps):.1f} to {max(ps):.1f} kbar): extra MD at strain {eps:+.3f}")
        points.append({**run_extra(s), "source": "extra", "linear_strain": eps})


def fit(a: argparse.Namespace) -> None:
    packed = Structure.from_file(a.packed)
    strains = loadfn(a.setup)["linear_strains"]
    points = []
    for p in sorted(a.runs.glob("*/md.json"), key=lambda p: int(p.parent.name.lstrip("s"))):
        points.append({**loadfn(p), "source": "grid", "linear_strain": strains[int(p.parent.name.lstrip("s"))]})

    def run_extra(s: Structure) -> dict:
        _, _, rows, p = run_md(s, a.ff, a.temperature, a.steps)
        return summary_md(s, rows, p)

    res, points = equilibrate(packed, points, run_extra, strains[1] - strains[0])
    eq = packed.copy()
    eq.scale_lattice(res["V0"])
    eq.to(filename=str(a.out_structure))
    res.update({"b0_GPa": res["b0_kbar"] / 10 if res["b0_kbar"] is not None else None,
                "density_g_cm3": float(eq.density), "n_atoms": len(eq), "composition": eq.composition.reduced_formula})
    a.out_fit.parent.mkdir(parents=True, exist_ok=True)
    a.out_fit.write_text(json.dumps(res, indent=2))
    write_csv(a.out_points, [{"volume_A3": p["volume"], "linear_strain": p["linear_strain"], "pressure_kbar": p["pressure"],
                              "pressure_final_kbar": p["pressure_final"], "epot_mean_eV": p["epot_mean"],
                              "temperature_mean_K": p["temperature_mean"], "source": p["source"]}
                             for p in sorted(points, key=lambda p: p["volume"])])
    from atomate2.common.jobs.eos import PostProcessEosPressure

    bm = PostProcessEosPressure._birch_murnaghan_pressure
    vs = np.linspace(min(p["volume"] for p in points), max(p["volume"] for p in points), 60)
    write_csv(a.out_curve, [{"volume_A3": float(v), "pressure_kbar": float(bm(v, res["b0_kbar"], res["b1"], res["V0"]))}
                            for v in vs])
    print(json.dumps({k: res[k] for k in ("V0", "b0_GPa", "b1", "bracketed", "extra_mds", "density_g_cm3")}))


def production(a: argparse.Namespace) -> None:
    from ase.io import write
    from pymatgen.io.ase import AseAtomsAdaptor

    s = Structure.from_file(a.structure)
    doc, traj, rows, p = run_md(s, a.ff, a.temperature, a.steps)
    doc.output.structure.to(filename=str(a.out_structure))
    frames = [traj.get_structure(i) for i in range(0, len(traj), TRAJ_EVERY)]
    atoms = [AseAtomsAdaptor.get_atoms(f) for f in frames]
    for at in atoms:
        at.info = {}  # frame properties come through as lists, which extxyz rejects
    write(str(a.out_traj), atoms, format="extxyz")
    write_csv(a.out_thermo, rows)
    write_csv(a.out_rdf, rdf(frames[len(frames) // 2:]))
    out = summary_md(s, rows, p)
    print(f"production V={s.volume:.2f} P={p:.2f} kbar T={out['temperature_mean']:.0f} K "
          f"Epot={out['epot_mean'] / len(s):.4f} eV/atom")


def quench(a: argparse.Namespace) -> None:
    s = Structure.from_file(a.structure)
    stages = []

    def stage(name: str, st: Structure, energy: float, temperature: float, converged="") -> None:
        stages.append({"stage": name, "temperature_K": temperature, "energy_per_atom_eV": energy / len(st),
                       "volume_A3": st.volume, "density_g_cm3": float(st.density), "converged": converged})
        print(f"{name}: E={energy / len(st):.4f} eV/atom rho={st.density:.3f} g/cm3")

    if a.mode == "fast":
        # FastQuenchMLFFMDMaker: relax, relax, static (common/flows/mpmorph.py:349).
        from atomate2.forcefields.flows.mpmorph import FastQuenchMLFFMDMaker

        fq = FastQuenchMLFFMDMaker.from_force_field_name(a.ff)
        for name, m in (("relax 1", fq.relax_maker), ("relax 2", fq.relax_maker2), ("static", fq.static_maker)):
            doc = m.make.original(m, s)
            s = doc.output.structure
            # Relaxes stop at 500 steps without raising; keep their state visible.
            stage(name, s, doc.output.energy, 0, getattr(doc, "is_force_converged", "") if "relax" in name else "")
    else:
        # SlowQuenchMLFFMDMaker defaults: holds at 3000 K down to 1000 K in 500 K steps (common/flows/mpmorph.py:453).
        from atomate2.forcefields.flows.mpmorph import SlowQuenchMLFFMDMaker

        sq = SlowQuenchMLFFMDMaker()
        for t in np.arange(sq.quench_start_temperature, sq.quench_end_temperature, -sq.quench_temperature_step):
            doc, _, rows, _ = run_md(s, a.ff, float(t), a.steps)
            s = doc.output.structure
            stage(f"{t:.0f} K", s, rows[-1]["epot_eV"], float(t))
    s.to(filename=str(a.out_structure))
    s.to(filename=str(a.out_cif))
    write_csv(a.out_rdf, rdf([s]))
    a.out_summary.write_text(json.dumps({"mode": a.mode, "force_field": a.ff, "n_atoms": len(s), "composition": s.composition.reduced_formula,
                                         "energy_per_atom_eV": stages[-1]["energy_per_atom_eV"],
                                         # 0 after the fast quench's static; the last hold's T after a slow quench.
                                         "final_temperature_K": stages[-1]["temperature_K"],
                                         "volume_A3": s.volume, "density_g_cm3": float(s.density),
                                         "stages": stages}, indent=2))


# --- selftest ------------------------------------------------------------------

def selftest() -> None:
    """Packing, volume grid, stress units, the P-V fit and its extension rule, RDF. No force field."""
    from ase.units import GPa

    assert abs(pressure_kbar([-1.0 * GPa] * 3 + [0, 0, 0]) - 10.0) < 1e-9  # 1 GPa compression = +10 kbar
    si = Structure.from_spacegroup("Fd-3m", Lattice.cubic(5.431), ["Si"], [[0, 0, 0]]) * 2
    flat = [{"epot_eV": -5.0, "temperature_K": 3000.0, "pressure_kbar": 10.0}] * 10
    check_md(flat, si, 3000)
    fused = Structure(Lattice.cubic(5), ["Si", "Si"], [[0, 0, 0], [0.06, 0, 0]])  # 0.3 A apart
    for rows, s in ((flat[:5] + [{**flat[0], "temperature_K": 1e7}] * 5, si), (flat, fused),
                    ([{**flat[0], "pressure_kbar": float("nan")}] * 10, si)):
        try:
            check_md(rows, s, 3000)
            raise AssertionError("blown-up MD accepted")
        except SystemExit as e:
            assert e.code == 3, e.code
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / "grid").mkdir()
        (d / "grid" / "s9.json").write_text("{}")  # left by an earlier run
        pack(argparse.Namespace(composition="Si", atoms=8, vol_per_atom=20.0, strain=0.2, n_volumes=5, ff=None,
                                out_packed=d / "packed.json", out_grid=d / "grid", out_setup=d / "setup.json"))
        packed = Structure.from_file(d / "packed.json")
        assert len(packed) == 8 and abs(packed.volume - 160) < 1e-6, packed.volume
        vols = [Structure.from_file(d / "grid" / f"s{i}.json").volume for i in range(5)]
        assert len(list((d / "grid").iterdir())) == 5
        assert np.allclose(vols, [160 * (1 + e) ** 3 for e in (-0.2, -0.1, 0, 0.1, 0.2)]), vols

    def bm_point(v: float, v0: float, b0: float = 1000.0, b1: float = 4.0, eps: float = 0.0) -> dict:
        from atomate2.common.jobs.eos import PostProcessEosPressure

        p = float(PostProcessEosPressure._birch_murnaghan_pressure(v, b0, b1, v0))
        return {"volume": v, "energy": 0.0, "pressure": p, "pressure_final": p, "epot_mean": 0.0,
                "temperature_mean": 0.0, "source": "grid", "linear_strain": eps}

    def run(packed: Structure, strains: list[float], **bm) -> tuple[dict, list[dict]]:
        v = packed.volume
        grid = [bm_point(v * (1 + e) ** 3, eps=e, **bm) for e in strains]
        return equilibrate(packed, grid, lambda s: bm_point(s.volume, **bm), strains[1] - strains[0])

    packed = Structure(Lattice.cubic(5.0), ["Si"], [[0, 0, 0]])
    wide = [-0.2, -0.1, 0, 0.1, 0.2]
    res, pts = run(packed, wide, v0=140.0)
    assert res["bracketed"] and res["extra_mds"] == 0 and abs(res["V0"] - 140) < 0.1 and abs(res["b0_kbar"] - 1000) < 5, res
    # V0 = 260 > Vmax = 216: every pressure is positive, so one grid step up (strain 0.3) brackets it.
    res, pts = run(packed, wide, v0=260.0)
    assert res["bracketed"] and res["extra_mds"] == 1 and abs(res["V0"] - 260) < 0.5, res
    assert abs(pts[-1]["linear_strain"] - 0.3) < 1e-9, pts[-1]
    # Reviewer probe: true V0 440 below a 640 A^3 grid at +-0.1 (all pressures negative). atomate2's
    # rule reports V0 1160 as bracketed; this one steps down once and finds 440.
    big = Structure(Lattice.cubic(640 ** (1 / 3)), ["Si"], [[0, 0, 0]])
    res, pts = run(big, [-0.1, -0.05, 0, 0.05, 0.1], v0=440.0, b0=174.0, b1=6.8)
    assert res["bracketed"] and abs(res["V0"] - 440) < 5 and res["extra_mds"] == 1, res
    assert min(p["volume"] for p in pts) > 0.5 * 640, pts
    capped = [{**bm_point(125 * (1 + e) ** 3, 260.0, eps=e), "source": "extra" if e > 0 else "grid"}
              for e in [*wide, 0.15]]  # three extra MDs already spent, V0 still above them
    try:
        equilibrate(packed, capped, lambda s: bm_point(s.volume, 260.0), 0.1)
        raise AssertionError("unbracketed V0 accepted")
    except SystemExit as e:
        assert "not bracketed after 3" in str(e), e

    g = rdf([si])
    first = next(r["r_A"] for r in g if r["g_r"] > 0)  # nearest-neighbour shell of diamond Si
    assert abs(first - 2.35) < 0.06, first
    print("selftest ok")


def main() -> None:
    if "--selftest" in sys.argv:
        selftest()
        return
    as_int = lambda x: int(float(x))  # noqa: E731  number params may arrive as "300.0"
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    k = sub.add_parser("pack")
    k.add_argument("--composition", required=True)
    k.add_argument("--atoms", type=as_int, required=True)
    k.add_argument("--vol-per-atom", type=float, required=True)
    k.add_argument("--strain", type=float, default=0.2)
    k.add_argument("--n-volumes", type=as_int, default=5)
    k.add_argument("--ff", required=True)
    k.add_argument("--out-packed", type=Path, required=True)
    k.add_argument("--out-grid", type=Path, required=True)
    k.add_argument("--out-setup", type=Path, required=True)
    for name in ("md", "fit", "production", "quench"):
        s = sub.add_parser(name)
        s.add_argument("--structure" if name != "fit" else "--packed", type=Path, required=True)
        s.add_argument("--ff", required=True)
        s.add_argument("--steps", type=as_int, required=True)
        if name != "quench":
            s.add_argument("--temperature", type=float, required=True)
    sub.choices["md"].add_argument("--out", type=Path, required=True)
    f = sub.choices["fit"]
    for opt in ("--runs", "--setup", "--out-structure", "--out-fit", "--out-points", "--out-curve"):
        f.add_argument(opt, type=Path, required=True)
    r = sub.choices["production"]
    for opt in ("--out-structure", "--out-traj", "--out-thermo", "--out-rdf"):
        r.add_argument(opt, type=Path, required=True)
    q = sub.choices["quench"]
    q.add_argument("--mode", choices=["fast", "slow"], required=True)
    for opt in ("--out-structure", "--out-cif", "--out-summary", "--out-rdf"):
        q.add_argument(opt, type=Path, required=True)
    a = p.parse_args()
    for key, v in vars(a).items():
        if key.startswith("out_") and v.suffix:
            v.parent.mkdir(parents=True, exist_ok=True)
    {"pack": pack, "md": md, "fit": fit, "production": production, "quench": quench}[a.cmd](a)


if __name__ == "__main__":
    main()

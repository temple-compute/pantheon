"""W-66 steps: host relax, endpoints, images, image relax, barrier.

A native split of atomate2 0.1.8 `CommonApproxNebMaker` /
`ForceFieldApproxNebFromEndpointsMaker` (common/flows/approx_neb.py). Each
step calls atomate2 in-process through `.original` (no jobflow store).
Structures move between tasks as pymatgen JSON.

Usage:
    neb.py host --structure Si.cif --ff MACE-MP-0 --out host.json
    neb.py endpoints --host host.json --sites sites.json --ion Li --ff MACE-MP-0 --out endpoints.json
    neb.py images --endpoints endpoints.json --sites sites.json --ion Li --n-images 5 \
        --sd fix_two_atoms --chgcar no_chgcar --out image_inputs/ --out-hops hops.json
    neb.py image --structure image_inputs/h0-1_i01.json --ion Li --ff MACE-MP-0 --out image_relaxes/h0-1_i01/
    neb.py barrier --endpoints endpoints.json --hops hops.json --relaxes image_relaxes/ --ion Li \
        --ff MACE-MP-0 --min-images 3 --out-barriers barriers.csv --out-profiles profiles.csv \
        --out-curve profile_fit.csv --out-json neb.json
    neb.py --selftest
"""

import argparse
import csv
import gzip
import json
import math
import shutil
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np
from monty.serialization import dumpfn, loadfn
from pymatgen.core import Element, Lattice, Structure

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


def _relax(structure: Structure, ff: str, relax_cell: bool):
    from atomate2.forcefields.jobs import ForceFieldRelaxMaker

    maker = ForceFieldRelaxMaker(force_field_name=ff, relax_cell=relax_cell)
    return maker.make.original(maker, structure)


def _calc(doc) -> dict:
    """The per-relax dict atomate2 passes between ApproxNEB jobs."""
    return {"energy": doc.output.energy, "structure": doc.output.structure, "initial_structure": doc.input.structure}


def host(a: argparse.Namespace) -> None:
    """Host relax (CommonApproxNebMaker.host_relax_maker), cell included."""
    doc = _relax(read_structure(a.structure), a.ff, relax_cell=True)
    s = doc.output.structure
    a.out.parent.mkdir(parents=True, exist_ok=True)
    s.to(filename=str(a.out))
    print(f"host {s.formula} V={s.volume:.4f} A3 E={doc.output.energy:.6f} eV converged={doc.is_force_converged}")


def _read_sites(path: Path) -> tuple[dict, list[str]]:
    spec = json.loads(path.read_text())
    sites, hops = {str(k): v for k, v in spec["sites"].items()}, list(spec["hops"])
    for h in hops:
        ini, fin = h.split("+")
        if ini not in sites or fin not in sites:
            raise ValueError(f"hop {h} uses a site missing from 'sites'")
    return sites, hops


def insert(host_s: Structure, ion: str, sites: dict, hops: list[str]) -> dict[str, Structure]:
    """Endpoint structures as get_endpoints_and_relax builds them: ion at index 0."""
    host_s = host_s.copy()
    if host_s.site_properties.get("magmom") is not None:
        host_s.remove_site_property("magmom")
    used = {i for h in hops for i in h.split("+")}
    out = {}
    for idx in sorted(used, key=int):
        s = host_s.copy()
        s.insert(0, ion, sites[idx])
        out[idx] = s
    return out


def endpoints(a: argparse.Namespace) -> None:
    """Insert the working ion at each endpoint site and relax at fixed cell."""
    sites, hops = _read_sites(a.sites)
    calcs = {}
    for idx, s in insert(Structure.from_file(a.host), a.ion, sites, hops).items():
        doc = _relax(s, a.ff, relax_cell=False)
        calcs[idx] = {**_calc(doc), "converged": doc.is_force_converged}
        print(f"endpoint {idx} E={calcs[idx]['energy']:.6f} eV converged={doc.is_force_converged}")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    dumpfn(calcs, a.out)


def min_hop_distance(ion: str) -> float:
    """min_hop_distance=True in atomate2: twice the average ionic radius."""
    el = Element(ion)
    r = getattr(el, "average_ionic_radius", None)
    return 2 * float(r) if r else float(el.atomic_radius)


def make_images(ep0: Structure, ep1: Structure, ion: str, n: int, sd: str, chgcar=None) -> list[Structure]:
    """Image inputs for one hop.

    With a host charge density: atomate2's get_pathfinder_results. Without one
    (the MLFF-only path): linear interpolation, giving the same count
    (n + 2 frames, endpoints dropped).
    """
    from atomate2.common.jobs.approx_neb import (
        add_selective_dynamics_two_fixed_sites,
        get_pathfinder_results,
        get_working_ion_index,
    )

    ep0, ep1 = ep0.copy(), ep1.copy()
    for s in (ep0, ep1):
        if s.site_properties.get("magmom") is not None:
            s.remove_site_property("magmom")
    mobile = get_working_ion_index(ep0, ion)
    if chgcar is not None:
        images = get_pathfinder_results(ep0, ep1, ion, n, chgcar)["images"]
    else:
        if mobile != get_working_ion_index(ep1, ion):
            raise ValueError("working ion index differs between endpoints")
        images = ep0.interpolate(ep1, nimages=n + 1, autosort_tol=0)[1:-1]
    assert len(images) == n, (len(images), n)
    if sd == "fix_two_atoms":
        images = [add_selective_dynamics_two_fixed_sites(im.copy(), mobile, ion) for im in images]
    return images


def check_chgcar(chg: Structure, host_s: Structure) -> None:
    """The pathfinder needs the charge density of the same cell as the endpoints."""
    if chg.composition != host_s.composition:
        raise SystemExit(f"CHGCAR cell is {chg.composition.formula}, the relaxed host is {host_s.composition.formula}")
    if not np.allclose(chg.lattice.abc, host_s.lattice.abc, rtol=0.05):
        raise SystemExit(f"CHGCAR lattice {np.round(chg.lattice.abc, 3).tolist()} A differs from the relaxed host "
                         f"{np.round(host_s.lattice.abc, 3).tolist()} A by more than 5 %")


def read_chgcar(path: Path):
    """Plain or gzipped CHGCAR: an upload keeps the declared name, and monty picks gzip from the extension."""
    from pymatgen.io.vasp.outputs import Chgcar

    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(path)
        if gz:
            src = Path(tmp) / "CHGCAR.gz"
            src.symlink_to(Path(path).resolve())
        try:
            return Chgcar.from_file(str(src))
        except Exception as e:
            raise SystemExit(f"{path}: not a VASP CHGCAR, plain or gzipped ({type(e).__name__}: {e})") from e


def images(a: argparse.Namespace) -> None:
    from atomate2.common.jobs.approx_neb import get_hop_distance_from_endpoints
    from emmet.core.neb import HopFailureReason

    _, hops = _read_sites(a.sites)
    calcs = loadfn(a.endpoints)
    chgcar = None
    if a.chgcar.stat().st_size > 0:
        chgcar = read_chgcar(a.chgcar)
        host_s = next(iter(calcs.values()))["structure"].copy()
        host_s.remove_sites([0])  # the inserted ion
        check_chgcar(chgcar.structure, host_s)
    dmin = min_hop_distance(a.ion)
    # The map takes every file here as an item: drop files left by an earlier run.
    shutil.rmtree(a.out, ignore_errors=True)
    a.out.mkdir(parents=True)
    meta = {}
    for h in hops:
        ini, fin = h.split("+")
        ep0, ep1 = calcs[ini]["structure"], calcs[fin]["structure"]
        dist = float(get_hop_distance_from_endpoints([ep0, ep1], a.ion))
        meta[h] = {"hop_distance": dist, "n_images": a.n_images,
                   "method": "pathfinder" if chgcar is not None else "linear", "skip_reasons": []}
        if dist < dmin:
            meta[h]["skip_reasons"].append(HopFailureReason.MIN_DIST.value)
            print(f"hop {h}: {dist:.3f} A < {dmin:.3f} A, skipped")
            continue
        for k, im in enumerate(make_images(ep0, ep1, a.ion, a.n_images, a.sd, chgcar), start=1):
            # Slot names stop at the first dot and reject '+': h0-1_i01.
            dumpfn({"hop": h, "image": k, "structure": im}, a.out / f"h{ini}-{fin}_i{k:02d}.json")
        print(f"hop {h}: {dist:.3f} A, {a.n_images} images ({meta[h]['method']})")
    a.out_hops.parent.mkdir(parents=True, exist_ok=True)
    dumpfn(meta, a.out_hops)
    if not any(a.out.iterdir()):
        sys.exit("no hop passed the minimum hop distance check")


def image(a: argparse.Namespace) -> None:
    """Fixed-cell relax of one image (get_images_and_relax per item)."""
    from atomate2.common.jobs.approx_neb import get_working_ion_index

    d = loadfn(a.structure)
    s = d["structure"]
    doc = _relax(s, a.ff, relax_cell=False)
    i = get_working_ion_index(s, a.ion)
    moved = float(np.linalg.norm(doc.output.structure[i].coords - s[i].coords))
    if "selective_dynamics" in s.site_properties:
        # The ion must stay where the path puts it, else the barrier collapses.
        assert moved < 1e-5, f"working ion moved {moved} A despite selective dynamics"
    a.out.mkdir(parents=True, exist_ok=True)
    dumpfn({"hop": d["hop"], "image": d["image"], **_calc(doc), "converged": doc.is_force_converged},
           a.out / "relax.json")
    print(f"hop {d['hop']} image {d['image']} E={doc.output.energy:.6f} eV ion moved {moved:.2e} A")


def _finite(x):
    return x if x is not None and math.isfinite(x) else None


def collate(ion: str, ep: list[dict], imgs: list[dict], min_images: int, skip: list[str]):
    """NebResult for one hop, as collate_images_single_hop / collate_results build it."""
    from atomate2.common.jobs.approx_neb import collate_images_single_hop
    from emmet.core.neb import HopFailureReason, NebResult
    from emmet.core.types.enums import TaskState

    if skip:
        return NebResult(state=TaskState.FAILED, failure_reasons=[HopFailureReason(r) for r in skip])
    return collate_images_single_hop.original(ion, ep, imgs, min_images_per_hop=min_images)


def barrier(a: argparse.Namespace) -> None:
    from scipy.interpolate import CubicSpline

    calcs = loadfn(a.endpoints)
    meta = loadfn(a.hops)
    done = {}
    for p in a.relaxes.glob("*/relax.json"):
        r = loadfn(p)
        done[(r["hop"], r["image"])] = r
    missing = {"energy": None, "structure": None, "initial_structure": None}
    rows, prof, curve, out = [], [], [], {}
    for h, m in meta.items():
        ini, fin = h.split("+")
        imgs = [done.get((h, k), missing) for k in range(1, m["n_images"] + 1)]
        res = collate(a.ion, [calcs[ini], calcs[fin]], imgs, a.min_images, m["skip_reasons"])
        ba = res.barrier_analysis
        fwd = _finite(res.forward_barrier)
        rev = _finite(res.reverse_barrier)
        n_ok = sum(im["structure"] is not None for im in imgs)
        state = res.state.value if res.state else ""
        failure = [r.value for r in res.failure_reasons or []]
        if n_ok < m["n_images"] and not m["skip_reasons"]:
            # A dropped image may be the saddle, so the spline can miss the barrier.
            state = "failed"
            failure.append(f"{m['n_images'] - n_ok} of {m['n_images']} images failed")
        rows.append({"hop": h, "hop_distance_A": round(m["hop_distance"], 4), "method": m["method"],
                     "images_ok": n_ok, "images": m["n_images"],
                     "images_unconverged": sum(im.get("converged") is False for im in imgs),
                     "forward_barrier_eV": "" if fwd is None else round(fwd, 4),
                     "reverse_barrier_eV": "" if rev is None else round(rev, 4),
                     "energy_range_eV": "" if res.barrier_energy_range is None else round(res.barrier_energy_range, 4),
                     "state": state, "failure": ";".join(failure)})
        if res.energies:
            e0 = res.energies[0]
            x = np.array(res.image_indices, float) / (m["n_images"] + 1)
            for k, xi, e in zip(res.image_indices, x, res.energies, strict=True):
                prof.append({"hop": h, "frame": k, "fraction": round(xi, 4), "energy_eV": round(e, 6),
                             "relative_eV": round(e - e0, 6)})
            # Same spline emmet's BarrierAnalysis fits (clamped ends).
            xs = np.array(ba.frame_index)
            sp = CubicSpline(xs, np.array(res.energies) - e0, bc_type="clamped")
            curve += [{"hop": h, "fraction": round(t, 4), "relative_eV": round(float(sp(t)), 6)}
                      for t in np.linspace(0, 1, 51)]
        out[h] = {"forward_barrier_eV": fwd, "reverse_barrier_eV": rev, "hop_distance_A": m["hop_distance"],
                  "ts_fraction": _finite(ba.ts_frame_index) if ba and fwd is not None else None,
                  "energies_eV": res.energies, "image_indices": res.image_indices,
                  "state": rows[-1]["state"], "failure_reasons": rows[-1]["failure"] or None,
                  "images": res.images}
        print(f"hop {h}: forward {fwd} eV, reverse {rev} eV, {n_ok}/{m['n_images']} images")
    for path, data in ((a.out_barriers, rows), (a.out_profiles, prof), (a.out_curve, curve)):
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0]) if data else ["hop"])
            w.writeheader()
            w.writerows(data)
    ok = [r["forward_barrier_eV"] for r in rows if r["state"] == "successful" and r["forward_barrier_eV"] != ""]
    host_s = next(iter(calcs.values()))["structure"].copy()
    host_s.remove_sites([0])  # the inserted ion
    summary = {"working_ion": a.ion, "force_field": a.ff, "host_formula": host_s.composition.reduced_formula,
               "nsites": len(host_s), "n_hops": len(rows), "hops_ok": len(ok),
               "min_forward_barrier_eV": min(ok) if ok else None, "hops": out}
    dumpfn(summary, a.out_json)
    print(json.dumps({k: v for k, v in summary.items() if k != "hops"}))


def _si_host() -> Structure:
    return Structure.from_spacegroup("Fd-3m", Lattice.cubic(5.43), ["Si"], [[0, 0, 0]])


def selftest() -> None:
    """Insertion, both image paths, selective dynamics and the barrier fit; no force field."""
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
    from ase.constraints import FixAtoms
    from pymatgen.io.ase import AseAtomsAdaptor
    from pymatgen.io.vasp import Poscar
    from pymatgen.io.vasp.outputs import Chgcar

    sites = {"0": [0.5, 0.5, 0.5], "1": [0.75, 0.75, 0.75]}
    eps = insert(_si_host(), "Li", sites, ["0+1"])
    assert len(eps["0"]) == 9 and eps["0"][0].species_string == "Li", eps["0"]
    assert abs(eps["0"][0].distance(eps["1"][0]) - 5.43 * 3**0.5 / 4) < 1e-6
    assert abs(min_hop_distance("Li") - 1.8) < 1e-6

    ims = make_images(eps["0"], eps["1"], "Li", 5, "fix_two_atoms")
    assert len(ims) == 5
    # Middle image puts Li on the hexagonal site (5/8, 5/8, 5/8).
    assert np.allclose(ims[2][0].frac_coords, [0.625] * 3), ims[2][0].frac_coords
    sd = ims[0].site_properties["selective_dynamics"]
    fixed = [i for i, v in enumerate(sd) if not any(v)]
    assert len(fixed) == 2 and fixed[0] == 0, fixed
    # selective_dynamics survives the JSON hand-off and becomes FixAtoms on the two sites.
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        dumpfn({"hop": "0+1", "image": 1, "structure": ims[0]}, d / "i.json")
        back = loadfn(d / "i.json")["structure"]
        cons = AseAtomsAdaptor.get_atoms(back).constraints
        assert len(cons) == 1 and isinstance(cons[0], FixAtoms), cons
        assert sorted(cons[0].index.tolist()) == fixed, cons[0].index

    # Pathfinder branch on a synthetic host charge density.
    x = np.linspace(0, 1, 10, endpoint=False)
    grid = 2 + np.cos(2 * np.pi * x)[:, None, None] + np.cos(2 * np.pi * x)[None, :, None] + 0 * x
    chg = Chgcar(Poscar(_si_host()), {"total": grid * _si_host().volume})
    pf = make_images(eps["0"], eps["1"], "Li", 3, "none", chg)
    assert len(pf) == 3 and "selective_dynamics" not in pf[0].site_properties
    check_chgcar(chg.structure, _si_host())
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "no_chgcar"
        chg.write_file(str(f))
        plain = f.read_bytes()
        for data in (plain, gzip.compress(plain)):
            f.write_bytes(data)
            back = read_chgcar(f)
            assert np.allclose(back.data["total"], chg.data["total"], rtol=1e-4) and len(back.structure) == 8
        f.write_bytes(gzip.compress(b"not a chgcar"))
        try:
            read_chgcar(f)
            raise AssertionError("garbage read as a CHGCAR")
        except SystemExit:
            pass
    for wrong in (_si_host().get_primitive_structure(), _si_host() * (1, 1, 2)):
        try:
            check_chgcar(chg.structure, wrong)
            raise AssertionError("mismatched CHGCAR accepted")
        except SystemExit:
            pass

    # Barrier on a synthetic profile with a 0.5 eV peak at the middle image.
    n = 5
    e = [-10 + 0.5 * math.sin(math.pi * k / (n + 1)) for k in range(n + 2)]
    ep = [{"energy": e[0], "structure": eps["0"], "initial_structure": eps["0"]},
          {"energy": e[-1], "structure": eps["1"], "initial_structure": eps["1"]}]
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        dumpfn({"0": ep[0], "1": ep[1]}, d / "ep.json")
        dumpfn({"0+0": {"hop_distance": 2.35, "n_images": n, "method": "linear", "skip_reasons": []},
                "0+1": {"hop_distance": 2.35, "n_images": n, "method": "linear", "skip_reasons": []},
                "1+1": {"hop_distance": 2.35, "n_images": n, "method": "linear", "skip_reasons": []},
                "1+0": {"hop_distance": 1.0, "n_images": n, "method": "linear", "skip_reasons": ["Linear distance traversed by working ion is below threshold."]}},
               d / "hops.json")
        for hop in ("0+0", "0+1"):
            for k, im in enumerate(ims, start=1):
                if hop == "0+1" and k == 4:
                    continue  # a dropped map slot
                (d / "r" / f"{hop}{k}").mkdir(parents=True)
                dumpfn({"hop": hop, "image": k, "energy": e[k], "structure": im, "initial_structure": im,
                        "converged": k != 2}, d / "r" / f"{hop}{k}" / "relax.json")
        ns = argparse.Namespace(endpoints=d / "ep.json", hops=d / "hops.json", relaxes=d / "r", ion="Li",
                                ff="none", min_images=3, out_barriers=d / "b.csv", out_profiles=d / "p.csv",
                                out_curve=d / "c.csv", out_json=d / "neb.json")
        barrier(ns)
        rows = {r["hop"]: r for r in csv.DictReader((d / "b.csv").open())}
        assert abs(float(rows["0+0"]["forward_barrier_eV"]) - 0.5) < 0.01 and rows["0+0"]["state"] == "successful", rows
        assert rows["0+0"]["images_unconverged"] == "1", rows
        # One dropped image fails the hop, so its barrier cannot set the headline.
        assert rows["0+1"]["images_ok"] == "4" and rows["0+1"]["state"] == "failed", rows
        assert rows["0+1"]["failure"] == "1 of 5 images failed" and rows["0+1"]["forward_barrier_eV"] != "", rows
        assert rows["1+1"]["state"] == "failed" and rows["1+1"]["forward_barrier_eV"] != "", rows
        assert loadfn(d / "neb.json")["hops_ok"] == 1
        assert rows["1+0"]["forward_barrier_eV"] == "" and rows["1+0"]["failure"].startswith("Linear distance"), rows
        json.loads((d / "neb.json").read_text())  # strict JSON: no -Infinity
        assert len(list(csv.DictReader((d / "c.csv").open()))) == 153  # three hops with energies
        assert loadfn(d / "neb.json")["host_formula"] == "Si"
    print("neb.py selftest: OK")


def main() -> None:
    if "--selftest" in sys.argv:
        selftest()
        return
    as_int = lambda x: int(float(x))  # noqa: E731  number params may arrive as "5.0"
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    h = sub.add_parser("host")
    h.add_argument("--structure", type=Path, required=True)
    h.add_argument("--ff", required=True)
    h.add_argument("--out", type=Path, required=True)
    e = sub.add_parser("endpoints")
    e.add_argument("--host", type=Path, required=True)
    e.add_argument("--sites", type=Path, required=True)
    e.add_argument("--ion", required=True)
    e.add_argument("--ff", required=True)
    e.add_argument("--out", type=Path, required=True)
    i = sub.add_parser("images")
    i.add_argument("--endpoints", type=Path, required=True)
    i.add_argument("--sites", type=Path, required=True)
    i.add_argument("--ion", required=True)
    i.add_argument("--n-images", type=as_int, default=5)
    i.add_argument("--sd", choices=["fix_two_atoms", "none"], default="fix_two_atoms")
    i.add_argument("--chgcar", type=Path, required=True)
    i.add_argument("--out", type=Path, required=True)
    i.add_argument("--out-hops", type=Path, required=True)
    m = sub.add_parser("image")
    m.add_argument("--structure", type=Path, required=True)
    m.add_argument("--ion", required=True)
    m.add_argument("--ff", required=True)
    m.add_argument("--out", type=Path, required=True)
    b = sub.add_parser("barrier")
    b.add_argument("--endpoints", type=Path, required=True)
    b.add_argument("--hops", type=Path, required=True)
    b.add_argument("--relaxes", type=Path, required=True)
    b.add_argument("--ion", required=True)
    b.add_argument("--ff", required=True)
    b.add_argument("--min-images", type=as_int, default=3)
    for k in ("barriers", "profiles", "curve", "json"):
        b.add_argument(f"--out-{k}", type=Path, required=True)
    a = p.parse_args()
    {"host": host, "endpoints": endpoints, "images": images, "image": image, "barrier": barrier}[a.cmd](a)


if __name__ == "__main__":
    main()

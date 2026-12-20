"""Quantum ESPRESSO band structure, DOS and projected DOS.

setup   read every structure, standardise it with SeeK-path (primitive cell and
        band path), fetch the SSSP pseudopotentials it needs from the Materials
        Cloud Archive, and write one spec file per structure.
run     the chain for one structure, all in one outdir: pw.x scf -> pw.x nscf on
        a denser uniform mesh (optimized tetrahedra) -> dos.x and projwfc.x ->
        pw.x bands along the path -> bands.x. The DOS steps run before the bands
        run because the bands run overwrites the eigenvalues in the outdir.
report  band gap (direct or indirect, with its k-points) from the path and from
        the uniform mesh, band and DOS/PDOS plots, CSV files and an HTML report.
"""

import argparse
import base64
import csv
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

HA_EV = 27.211386245988
SSSP_MIRRORS = (
    "https://archive.materialscloud.org/api/records/rcyfm-68h65/files",
    "https://materialscloud-archive-failover.cineca.it/api/records/rcyfm-68h65/files",
)
SSSP_VERSION = "1.3.0"
MAX_ATOMS, MAX_ELECTRONS = 10, 52  # primitive cell, valence (SSSP)
OVERRIDE_KEYS = {"occupations", "smearing", "degauss"}
LABELS = {"GAMMA": "Γ", "SIGMA": "Σ", "DELTA": "Δ", "LAMBDA": "Λ"}


def fetch(path: str) -> bytes:
    """Download a file of the SSSP record, trying the archive and then its failover copy."""
    errors = []
    for attempt in range(3):
        for base in SSSP_MIRRORS:
            req = urllib.request.Request(f"{base}/{path}/content", headers={"User-Agent": "horus-workflow"})
            try:
                with urllib.request.urlopen(req, timeout=300) as r:
                    return r.read()
            except OSError as e:
                errors.append(f"{base}: {e}")
        time.sleep(15 * (attempt + 1))
    sys.exit(f"download failed: {path}: {errors[-2:]}")


def overrides(path: Path) -> dict:
    """Optional <name>.json next to a structure: its own occupations, smearing and degauss."""
    side = path.with_suffix(".json")
    if not side.exists():
        return {}
    data = json.loads(side.read_text())
    bad = set(data) - OVERRIDE_KEYS
    if bad or data.get("occupations", "smearing") not in ("smearing", "fixed"):
        sys.exit(f"{side.name}: only occupations (smearing or fixed), smearing and degauss are allowed")
    return data


def ecut_value(text: str, sssp: float) -> float:
    """`sssp`, `sssp*F` (a multiple of the largest SSSP cutoff) or a number in Ry."""
    m = re.fullmatch(r"\s*sssp\s*(?:\*\s*([\d.]+))?\s*", text.lower())
    value = sssp * float(m.group(1) or 1) if m else float(text)
    if value < 10:
        sys.exit(f"ecutwfc {value:g} Ry is too low")
    return value


def pseudo_valence(upf: Path) -> float:
    """z_valence from a UPF header (v1 or v2)."""
    head = upf.read_text(errors="replace")[:20000]
    m = re.search(r'z_valence\s*=\s*"\s*([-\d.EeDd+]+)', head)
    if m:
        return float(m.group(1).replace("D", "E").replace("d", "e"))
    m = re.search(r"^\s*([-\d.EeDd+]+)\s+Z valence", head, re.M)
    if m:
        return float(m.group(1).replace("D", "E").replace("d", "e"))
    sys.exit(f"{upf.name}: no z_valence in the header")


def kmesh(cell, spacing: float) -> list[int]:
    """Mesh with at most `spacing` (1/Angstrom, 2*pi included) between k-points."""
    rec = cell.reciprocal() * 2 * math.pi
    return [max(1, math.ceil(float(sum(x * x for x in b) ** 0.5) / spacing)) for b in rec]


def setup(a: argparse.Namespace) -> None:
    import seekpath
    from ase import Atoms
    from ase.io import read

    files = sorted(p for p in Path(a.structures).iterdir() if p.is_file() and not p.name.startswith(".") and p.suffix.lower() != ".json")
    if not files:
        sys.exit("the structures folder has no structure files")
    structures, skipped = {}, {}
    for f in files:
        name = re.sub(r"[^A-Za-z0-9_.-]", "_", f.stem)
        try:
            atoms = read(f)
            if not atoms.pbc.all() or atoms.cell.volume < 1:
                raise ValueError("needs a periodic 3D cell")
            # SeeK-path primitive cell and explicit band path (HPKOT conventions).
            sp = seekpath.get_explicit_k_path((atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers), reference_distance=a.path_step)
        except Exception as e:  # one unreadable file is listed, the others run
            skipped[f.name] = str(e)[:300]
            print(f"{f.name}: skipped: {e}", file=sys.stderr)
            continue
        prim = Atoms(numbers=sp["primitive_types"], cell=sp["primitive_lattice"], scaled_positions=sp["primitive_positions"], pbc=True)
        prim.wrap()
        # Sized from measured chains on the node: ZnO (4 atoms, 52 electrons)
        # and Al2O3 (10 atoms, 48 electrons) take 27 min each, two at a time.
        if len(prim) > MAX_ATOMS:
            skipped[f.name] = f"{len(prim)} atoms in the primitive cell; this flow takes up to {MAX_ATOMS}"
            continue
        if name in structures:
            sys.exit(f"two structures named {name}")
        structures[name] = (f, prim, sp)
    if not structures:
        sys.exit(f"no structure could be read: {skipped}")

    library = f"SSSP_{SSSP_VERSION}_PBE_{a.library}"
    table = json.loads(fetch(f"{library}.json"))
    elements = sorted({s for _, atoms, _ in structures.values() for s in atoms.get_chemical_symbols()})
    missing = [e for e in elements if e not in table]
    if missing:
        sys.exit(f"{library} has no pseudopotential for {missing}")
    wanted = {table[e]["filename"]: e for e in elements}
    pseudo_dir = Path(a.out_pseudos)
    pseudo_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(fetch(f"{library}.tar.gz")), mode="r:gz") as tar:
        for member in tar.getmembers():
            base = Path(member.name).name
            if member.isfile() and base in wanted:
                data = tar.extractfile(member).read()
                if hashlib.md5(data).hexdigest() != table[wanted[base]]["md5"]:
                    sys.exit(f"{base}: md5 does not match the SSSP table")
                (pseudo_dir / base).write_bytes(data)
    if set(wanted) - {p.name for p in pseudo_dir.iterdir()}:
        sys.exit("some pseudopotentials were not found in the SSSP archive")
    zval = {e: pseudo_valence(pseudo_dir / table[e]["filename"]) for e in elements}

    out = Path(a.out_specs)
    out.mkdir(parents=True, exist_ok=True)
    summary = {"library": library, "structures": {}, "skipped": skipped}
    for name, (f, prim, sp) in structures.items():
        els = sorted(set(prim.get_chemical_symbols()))
        dual = max(4.0, float(a.dual) if a.dual != "auto" else max(table[e]["cutoff_rho"] / table[e]["cutoff_wfc"] for e in els))
        ecut = ecut_value(a.ecutwfc, max(table[e]["cutoff_wfc"] for e in els))
        occ = {"occupations": a.occupations, "smearing": a.smearing, "degauss": a.degauss, **overrides(f)}
        nelec = sum(zval[s] for s in prim.get_chemical_symbols())
        if nelec > MAX_ELECTRONS:
            skipped[f.name] = f"{nelec:g} valence electrons in the primitive cell; this flow takes up to {MAX_ELECTRONS}"
            continue
        nocc = math.ceil(nelec / 2 - 1e-6)
        labels = [LABELS.get(lab, lab) if lab else "" for lab in sp["explicit_kpoints_labels"]]
        spec = {
            "structure": name,
            "formula": prim.get_chemical_formula(),
            "symbols": prim.get_chemical_symbols(),
            "cell": prim.cell.tolist(),
            "positions": prim.positions.tolist(),
            "species": {e: {"upf": table[e]["filename"], "mass": float(prim[prim.get_chemical_symbols().index(e)].mass)} for e in els},
            **occ,
            "ecutwfc": ecut,
            "ecutrho": ecut * dual,
            "kmesh_scf": kmesh(prim.cell, a.kspacing),
            "kmesh_nscf": kmesh(prim.cell, a.nscf_kspacing),
            "nelec": nelec,
            "nbnd": nocc + max(int(a.empty_bands), 4),
            "path_k_crystal": [list(map(float, k)) for k in sp["explicit_kpoints_rel"]],
            "path_x": [float(x) for x in sp["explicit_kpoints_linearcoord"]],
            "path_labels": labels,
            "path": [[LABELS.get(p, p), LABELS.get(q, q)] for p, q in sp["path"]],
            "spacegroup": f"{sp['spacegroup_international']} ({sp['spacegroup_number']})",
            "bravais": sp["bravais_lattice_extended"],
        }
        (out / f"{name}.json").write_text(json.dumps(spec))
        summary["structures"][name] = {
            "file": f.name,
            **{k: spec[k] for k in ("formula", "spacegroup", "bravais", "ecutwfc", "ecutrho", "kmesh_scf", "kmesh_nscf", "nelec", "nbnd", "path", "occupations", "smearing", "degauss")},
            "natoms": len(prim),
            "pseudos": {e: table[e]["filename"] for e in els},
            "path_points": len(spec["path_x"]),
        }
        print(f"{name}: {spec['formula']} {spec['spacegroup']}, {ecut:g}/{ecut * dual:g} Ry, scf k {spec['kmesh_scf']}, nscf k {spec['kmesh_nscf']}, nbnd {spec['nbnd']}, {len(spec['path_x'])} path points, {occ['occupations']}")
    if not summary["structures"]:
        sys.exit(f"no structure fits this flow: {skipped}")
    Path(a.out_setup).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out_setup).write_text(json.dumps(summary, indent=2))


def pw_input(p: dict, calc: str, pseudo_dir: Path, outdir: Path) -> str:
    nat = len(p["symbols"])
    lines = ["&CONTROL", f"  calculation = '{calc}'", "  prefix = 'pw'", f"  outdir = '{outdir}'", f"  pseudo_dir = '{pseudo_dir}'"]
    if calc == "scf":
        # nscf and bands read only the charge density, not the scf wavefunctions.
        lines.append("  disk_io = 'nowf'")
    lines += ["/", "&SYSTEM", "  ibrav = 0", f"  nat = {nat}", f"  ntyp = {len(p['species'])}", f"  ecutwfc = {p['ecutwfc']:.4f}", f"  ecutrho = {p['ecutrho']:.4f}"]
    if calc != "scf":
        lines.append(f"  nbnd = {p['nbnd']}")
    if calc == "nscf":
        lines.append("  occupations = 'tetrahedra_opt'")
    elif p["occupations"] == "fixed":
        lines.append("  occupations = 'fixed'")
    else:
        lines += ["  occupations = 'smearing'", f"  smearing = '{p['smearing']}'", f"  degauss = {p['degauss']:.6f}"]
    lines += ["/", "&ELECTRONS", f"  conv_thr = {1e-10 * nat:.3e}", "  electron_maxstep = 200"]
    if calc != "scf":
        # Converge the empty bands as tightly as the occupied ones.
        lines.append("  diago_full_acc = .true.")
    lines += ["/", "ATOMIC_SPECIES"]
    lines += [f"  {e} {s['mass']:.4f} {s['upf']}" for e, s in p["species"].items()]
    lines.append("CELL_PARAMETERS angstrom")
    lines += ["  " + " ".join(f"{x:.10f}" for x in v) for v in p["cell"]]
    lines.append("ATOMIC_POSITIONS angstrom")
    lines += [f"  {s} " + " ".join(f"{x:.10f}" for x in r) for s, r in zip(p["symbols"], p["positions"])]
    if calc == "bands":
        # A 'bands' run takes the list as given: no symmetry reduction, no nosym needed.
        lines.append("K_POINTS crystal")
        lines.append(f"  {len(p['path_k_crystal'])}")
        lines += ["  " + " ".join(f"{x:.8f}" for x in k) + " 1" for k in p["path_k_crystal"]]
    else:
        mesh = p["kmesh_scf" if calc == "scf" else "kmesh_nscf"]
        lines += ["K_POINTS automatic", "  " + " ".join(map(str, mesh)) + " 0 0 0"]
    return "\n".join(lines) + "\n"


def parse_pw(text: str) -> dict:
    res = {"job_done": "JOB DONE" in text}
    if "convergence has been achieved" in text or "End of band structure calculation" in text:
        res["converged"] = "convergence NOT achieved" not in text
    m = re.search(r"the Fermi energy is\s+(-?[\d.]+)\s+ev", text)
    if m:
        res["fermi_ev"] = float(m.group(1))
    m = re.search(r"highest occupied, lowest unoccupied level \(ev\):\s+(-?[\d.]+)\s+(-?[\d.]+)", text)
    if m:
        res["homo_ev"], res["lumo_ev"] = float(m.group(1)), float(m.group(2))
    m = re.search(r"highest occupied level \(ev\):\s+(-?[\d.]+)", text)
    if m:
        res["homo_ev"] = float(m.group(1))
    m = re.search(r"number of k points=\s*(\d+)", text)
    if m:
        res["nks"] = int(m.group(1))
    m = re.search(r"convergence has been achieved in\s+(\d+)\s+iterations", text)
    if m:
        res["scf_iterations"] = int(m.group(1))
    m = re.search(r"Estimated max dynamical RAM per process >\s+([\d.]+\s+\w+)", text)
    if m:
        res["ram_per_process"] = m.group(1)
    m = re.search(r"c_bands:\s+(\d+)\s+eigenvalues not converged", text)
    if m:
        res["unconverged_eigenvalue_warnings"] = len(re.findall(r"eigenvalues not converged", text))
    return res


def read_xml(path: Path) -> dict:
    """k-points (crystal) and eigenvalues (eV) from a pw.x data-file-schema.xml."""
    root = ET.parse(path).getroot()
    out = root.find("output")
    alat = float(out.find("atomic_structure").get("alat"))
    at = [[float(x) / alat for x in out.find(f"atomic_structure/cell/a{i}").text.split()] for i in (1, 2, 3)]
    ks, eigs, wts = [], [], []
    for kse in out.iter("ks_energies"):
        kp = kse.find("k_point")
        kc = [float(x) for x in kp.text.split()]
        ks.append([sum(kc[j] * at[i][j] for j in range(3)) for i in range(3)])
        wts.append(float(kp.get("weight")))
        eigs.append([float(x) * HA_EV for x in kse.find("eigenvalues").text.split()])
    bs = out.find("band_structure")
    res = {"k_crystal": ks, "weights": wts, "eig_ev": eigs, "nelec": float(bs.find("nelec").text)}
    ef = bs.find("fermi_energy")
    if ef is not None:
        res["fermi_ev"] = float(ef.text) * HA_EV
    return res


def read_bands_dat(path: Path) -> list[list[float]]:
    """Band energies (eV) per k-point from the bands.x filband file."""
    text = path.read_text()
    m = re.search(r"nbnd=\s*(\d+),\s*nks=\s*(\d+)", text)
    nbnd, nks = int(m.group(1)), int(m.group(2))
    nums = [float(x) for x in text[text.index("/") + 1 :].split()]
    per = 3 + nbnd
    return [nums[i * per + 3 : (i + 1) * per] for i in range(nks)]


def tool(exe: str, np_: int, inp: Path, out: Path, cwd: Path, extra: list[str] | None = None) -> tuple[int, float]:
    t0 = time.time()
    with open(out, "w") as log:
        proc = subprocess.run(["mpiexec", "-n", str(np_), exe, *(extra or []), "-in", str(inp)], stdout=log, stderr=subprocess.STDOUT, cwd=cwd)
    return proc.returncode, round(time.time() - t0, 2)


def run(a: argparse.Namespace) -> None:
    p = json.loads(Path(a.spec).read_text())
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    scratch = (out / "tmp").resolve()
    pseudos = Path(a.pseudos).resolve()
    np_ = max(1, a.np)
    res = {k: p[k] for k in ("structure", "formula", "ecutwfc", "ecutrho", "kmesh_scf", "kmesh_nscf", "nbnd", "nelec", "occupations")}
    res["mpi_ranks"], res["steps"] = np_, {}

    def step(name: str, exe: str, text: str, extra: list[str] | None = None) -> str:
        inp = out / f"{name}.in"
        inp.write_text(text)
        code, secs = tool(exe, np_, inp, out / f"{name}.out", out, extra)
        log = (out / f"{name}.out").read_text(errors="replace")
        res["steps"][name] = {"exit_code": code, "seconds": secs, **(parse_pw(log) if exe == "pw.x" else {"job_done": "JOB DONE" in log})}
        print(json.dumps({name: res["steps"][name]}))
        if code != 0 or not res["steps"][name]["job_done"] or res["steps"][name].get("converged") is False:
            (out / "chain.json").write_text(json.dumps(res, indent=2))
            sys.exit(f"{name} failed (exit {code}); see {name}.out")
        return log

    pools = ["-nk", str(np_)] if np_ > 1 else []
    step("scf", "pw.x", pw_input(p, "scf", pseudos, scratch), pools)
    step("nscf", "pw.x", pw_input(p, "nscf", pseudos, scratch), pools)
    shutil.copy(scratch / "pw.save" / "data-file-schema.xml", out / "nscf.xml")
    # The DOS window ends 10 eV above the nscf Fermi level: the tetrahedron DOS
    # time grows with the window, and the plots stop at +8 eV.
    emax = f"\n  Emax = {res['steps']['nscf']['fermi_ev'] + 10:.2f}" if "fermi_ev" in res["steps"]["nscf"] else ""
    step("dos", "dos.x", f"&DOS\n  prefix = 'pw'\n  outdir = '{scratch}'\n  fildos = 'pw.dos'\n  DeltaE = 0.01{emax}\n/\n")
    log = step("projwfc", "projwfc.x", f"&PROJWFC\n  prefix = 'pw'\n  outdir = '{scratch}'\n  filpdos = 'pw'\n  DeltaE = 0.01{emax}\n/\n")
    m = re.search(r"Spilling Parameter:\s+([\d.]+)", log)
    res["spilling"] = float(m.group(1)) if m else None
    step("bands", "pw.x", pw_input(p, "bands", pseudos, scratch), pools)
    shutil.copy(scratch / "pw.save" / "data-file-schema.xml", out / "bands.xml")
    # lsym = .false.: the plot orders bands by energy; no symmetry labels needed.
    step("bandsx", "bands.x", f"&BANDS\n  prefix = 'pw'\n  outdir = '{scratch}'\n  filband = 'bands.dat'\n  lsym = .false.\n/\n")
    shutil.rmtree(scratch, ignore_errors=True)
    shutil.copy(a.spec, out / "spec.json")
    res["ok"] = True
    (out / "chain.json").write_text(json.dumps(res, indent=2))


def band_edges(eigs: list[list[float]], nocc: int) -> dict | None:
    """VBM, CBM and their k indices for nocc filled bands; None for a metal."""
    if nocc < 1 or any(len(e) <= nocc for e in eigs):
        return None
    vb = [e[nocc - 1] for e in eigs]
    cb = [e[nocc] for e in eigs]
    iv = max(range(len(vb)), key=vb.__getitem__)
    ic = min(range(len(cb)), key=cb.__getitem__)
    if cb[ic] - vb[iv] <= 1e-3:
        return None
    idir = min(range(len(vb)), key=lambda i: cb[i] - vb[i])
    return {"vbm_ev": vb[iv], "cbm_ev": cb[ic], "gap_ev": cb[ic] - vb[iv], "ik_vbm": iv, "ik_cbm": ic, "direct_gap_ev": cb[idir] - vb[idir], "ik_direct": idir}


def where(spec: dict, i: int) -> str:
    """A path index as a label or a fraction of its segment."""
    labels, x = spec["path_labels"], spec["path_x"]
    if labels[i]:
        return labels[i]
    lo = max(j for j in range(i + 1) if labels[j])
    hi = min(j for j in range(i, len(labels)) if labels[j])
    frac = (x[i] - x[lo]) / (x[hi] - x[lo]) if x[hi] > x[lo] else 0
    return f"{frac:.2f} of {labels[lo]}–{labels[hi]}"


def kfmt(k: list[float]) -> str:
    return "(" + ", ".join(f"{v:.3f}" for v in k) + ")"


def read_pdos(folder: Path) -> tuple[list[float], dict]:
    """Sum projwfc ldos columns per element and orbital: {'Si s': [...], ...}."""
    energies, curves = None, {}
    for f in sorted(folder.glob("pw.pdos_atm#*")):
        m = re.search(r"\(([A-Za-z]+)\d*\)_wfc#\d+\(([spdf])", f.name)
        if not m:
            continue
        rows = [line.split() for line in f.read_text().splitlines() if line.strip() and not line.startswith("#")]
        if energies is None:
            energies = [float(r[0]) for r in rows]
        key = f"{m.group(1)} {m.group(2)}"
        vals = [float(r[1]) for r in rows]
        curves[key] = [a + b for a, b in zip(curves.get(key, [0.0] * len(vals)), vals)]
    return energies or [], curves


def report(a: argparse.Namespace) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    info = json.loads(Path(a.setup).read_text())
    chains = {}
    for f in Path(a.runs).rglob("chain.json"):
        c = json.loads(f.read_text())
        chains[c["structure"]] = (c, f.parent)
    names = [n for n in info["structures"] if n in chains and chains[n][0].get("ok")]
    failed = {n: next((f"{k} failed" for k, v in chains[n][0]["steps"].items() if v.get("exit_code") or not v.get("job_done") or v.get("converged") is False), "failed") if n in chains else "no output" for n in info["structures"] if n not in names}
    failed.update({k: f"skipped: {v}" for k, v in info.get("skipped", {}).items()})

    results, band_rows, dos_rows, pdos_rows = {}, [], [], []
    fig, axes = plt.subplots(max(1, len(names)), 2, figsize=(11, 4.6 * max(1, len(names))), squeeze=False, gridspec_kw={"width_ratios": [2.2, 1]})
    for row, name in enumerate(names):
        c, folder = chains[name]
        spec = json.loads((folder / "spec.json").read_text())
        nscf = read_xml(folder / "nscf.xml")
        path_e = read_bands_dat(folder / "bands.dat")
        # An unconverged Davidson step can leave a spurious eigenvalue far below
        # the lowest band (seen at -172 eV in Al2O3); it would shift the band
        # index of every state above it, so drop it and count it. The floor is
        # the band bottom on the mesh (1st percentile, so a stray value there
        # cannot set it) minus 5 eV.
        bottoms = sorted(e[0] for e in nscf["eig_ev"])
        floor = bottoms[len(bottoms) // 100] - 5
        ghosts = sum(v < floor for e in nscf["eig_ev"] + path_e for v in e)
        nscf["eig_ev"], path_e = ([[v for v in e if v >= floor] for e in eigs] for eigs in (nscf["eig_ev"], path_e))
        top = min(len(e) for e in nscf["eig_ev"] + path_e)  # same band count at every k
        nscf["eig_ev"], path_e = [e[:top] for e in nscf["eig_ev"]], [e[:top] for e in path_e]
        nocc = round(spec["nelec"] / 2) if abs(spec["nelec"] / 2 - round(spec["nelec"] / 2)) < 1e-6 else 0
        mesh_edges = band_edges(nscf["eig_ev"], nocc)
        path_edges = band_edges(path_e, nocc)
        metal = mesh_edges is None or path_edges is None
        ef_nscf = c["steps"]["nscf"].get("fermi_ev", nscf.get("fermi_ev"))
        if metal:
            ref, ref_name = ef_nscf, "Fermi level (nscf, tetrahedra)"
        else:
            ref, ref_name = max(mesh_edges["vbm_ev"], path_edges["vbm_ev"]), "VBM"
        r = {
            "formula": spec["formula"],
            "spacegroup": info["structures"][name]["spacegroup"],
            "metal": metal,
            "energy_zero": ref_name,
            "energy_zero_ev": round(ref, 4),
            "fermi_ev_scf": c["steps"]["scf"].get("fermi_ev"),
            "fermi_ev_nscf": ef_nscf,
            "homo_ev_scf": c["steps"]["scf"].get("homo_ev"),
            "ecutwfc_ry": spec["ecutwfc"],
            "ecutrho_ry": spec["ecutrho"],
            "kmesh_scf": "x".join(map(str, spec["kmesh_scf"])),
            "kmesh_nscf": "x".join(map(str, spec["kmesh_nscf"])),
            "nscf_irreducible_k": c["steps"]["nscf"].get("nks"),
            "path_k": c["steps"]["bands"].get("nks"),
            "nbnd": spec["nbnd"],
            "occupations_scf": spec["occupations"],
            "spilling": c.get("spilling"),
            "spurious_eigenvalues_dropped": ghosts,
            "seconds": {k: v["seconds"] for k, v in c["steps"].items()},
        }
        if not metal:
            pe, me = path_edges, mesh_edges
            r["gap_path"] = {
                "gap_ev": round(pe["gap_ev"], 4),
                "type": "direct" if pe["ik_vbm"] == pe["ik_cbm"] or abs(pe["direct_gap_ev"] - pe["gap_ev"]) < 1e-3 else "indirect",
                "vbm_k_crystal": spec["path_k_crystal"][pe["ik_vbm"]],
                "vbm_at": where(spec, pe["ik_vbm"]),
                "cbm_k_crystal": spec["path_k_crystal"][pe["ik_cbm"]],
                "cbm_at": where(spec, pe["ik_cbm"]),
                "smallest_direct_gap_ev": round(pe["direct_gap_ev"], 4),
                "smallest_direct_gap_at": where(spec, pe["ik_direct"]),
            }
            r["gap_mesh"] = {
                "gap_ev": round(me["gap_ev"], 4),
                "vbm_k_crystal": nscf["k_crystal"][me["ik_vbm"]],
                "cbm_k_crystal": nscf["k_crystal"][me["ik_cbm"]],
                "smallest_direct_gap_ev": round(me["direct_gap_ev"], 4),
            }
            r["gap_ev"] = round(min(pe["gap_ev"], me["gap_ev"]), 4)
            r["gap_type"] = r["gap_path"]["type"] if pe["gap_ev"] <= me["gap_ev"] else ("direct" if me["ik_vbm"] == me["ik_cbm"] else "indirect")
        results[name] = r

        x = spec["path_x"]
        for ik, (k, e) in enumerate(zip(spec["path_k_crystal"], path_e)):
            for ib, en in enumerate(e):
                band_rows.append({"structure": name, "k_index": ik, "distance_inv_a": x[ik], "label": spec["path_labels"][ik], "kx": k[0], "ky": k[1], "kz": k[2], "band": ib + 1, "energy_ev": en, "energy_minus_zero_ev": en - ref})
        dos_lines = [line.split() for line in (folder / "pw.dos").read_text().splitlines() if line.strip() and not line.startswith("#")]
        for d in dos_lines:
            dos_rows.append({"structure": name, "energy_ev": float(d[0]), "energy_minus_zero_ev": float(d[0]) - ref, "dos_states_per_ev": float(d[1]), "integrated_dos": float(d[2])})
        pe_grid, curves = read_pdos(folder)
        for key, vals in curves.items():
            for en, v in zip(pe_grid, vals):
                pdos_rows.append({"structure": name, "orbital": key, "energy_ev": en, "energy_minus_zero_ev": en - ref, "pdos_states_per_ev": v})

        lo = max(min(min(e) for e in path_e) - ref - 1, -15)
        hi = min(min(e[-1] for e in path_e) - ref, 8)
        ax = axes[row][0]
        for ib in range(len(path_e[0])):
            ax.plot(x, [e[ib] - ref for e in path_e], color="#2b6cb0", lw=1)
        ticks = [(xi, lab) for xi, lab in zip(x, spec["path_labels"]) if lab]
        merged = {}  # rounded x -> (x, label); a path break shares one x
        for xi, lab in ticks:
            key = round(xi, 6)
            old = merged.get(key, (xi, lab))[1]
            merged[key] = (xi, lab if old == lab else f"{old}|{lab}")
        for xi, _ in merged.values():
            ax.axvline(xi, color="#999", lw=0.5)
        ax.set_xticks([m[0] for m in merged.values()], [m[1] for m in merged.values()])
        ax.axhline(0, color="#c53030", lw=0.8, ls="--")
        if not metal:
            ax.plot(x[path_edges["ik_vbm"]], path_edges["vbm_ev"] - ref, "o", color="#2f855a")
            ax.plot(x[path_edges["ik_cbm"]], path_edges["cbm_ev"] - ref, "o", color="#2f855a")
        ax.set_xlim(x[0], x[-1])
        ax.set_ylim(lo, hi)
        ax.set_ylabel(f"E − {('E_F' if metal else 'VBM')} (eV)")
        title = f"{name} ({spec['formula']}), PBE: " + ("metal" if metal else f"{r['gap_type']} gap {r['gap_ev']:.3f} eV")
        ax.set_title(title, fontsize=10)
        ax = axes[row][1]
        ax.plot([float(d[1]) for d in dos_lines], [float(d[0]) - ref for d in dos_lines], color="#222", lw=1, label="total (dos.x)")
        for key, vals in sorted(curves.items()):
            ax.plot(vals, [en - ref for en in pe_grid], lw=1, label=key)
        ax.axhline(0, color="#c53030", lw=0.8, ls="--")
        ax.set_ylim(lo, hi)
        # scale to the window: semicore peaks below it would flatten the rest
        shown = [float(d[1]) for d in dos_lines if lo <= float(d[0]) - ref <= hi]
        shown += [v for vals in curves.values() for v, en in zip(vals, pe_grid) if lo <= en - ref <= hi]
        ax.set_xlim(0, 1.05 * max(shown) if shown and max(shown) > 0 else None)
        ax.set_xlabel("DOS (states/eV)")
        ax.legend(fontsize=7)
    fig.tight_layout()
    png = Path(a.out_png)
    png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png, dpi=110)

    for path, rows in ((a.out_bands_csv, band_rows), (a.out_dos_csv, dos_rows), (a.out_pdos_csv, pdos_rows)):
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ["structure"])
            w.writeheader()
            for row_ in rows:
                w.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in row_.items()})
    out = {"library": info["library"], "failed": failed, "structures": results}
    Path(a.out_json).write_text(json.dumps(out, indent=2))

    html = [
        "<!doctype html><meta charset='utf-8'><title>QE bands and DOS</title>",
        "<style>body{font-family:system-ui,sans-serif;margin:2em;max-width:1100px}table{border-collapse:collapse;font-size:13px;margin:1em 0}"
        "td,th{border:1px solid #ccc;padding:3px 7px;text-align:right}th{background:#f4f4f4}</style>",
        "<h1>Quantum ESPRESSO band structure and DOS</h1>",
        f"<p>Pseudopotentials: {info['library']} (Materials Cloud Archive). PBE gaps are typically well below experimental gaps.</p>",
        "<table><tr><th>structure</th><th>gap (eV)</th><th>type</th><th>VBM</th><th>CBM</th><th>gap on mesh (eV)</th><th>E_F nscf (eV)</th><th>cutoffs (Ry)</th><th>k scf / nscf</th><th>nbnd</th><th>spilling</th></tr>",
    ]
    for name, r in results.items():
        if r["metal"]:
            gap = ["0 (metal)", "", "", "", ""]
        else:
            g = r["gap_path"]
            gap = [f"{r['gap_ev']:.3f}", r["gap_type"], f"{g['vbm_at']} {kfmt(g['vbm_k_crystal'])}", f"{g['cbm_at']} {kfmt(g['cbm_k_crystal'])}", f"{r['gap_mesh']['gap_ev']:.3f}"]
        html.append(
            f"<tr><td>{name} ({r['formula']}, {r['spacegroup']})</td>" + "".join(f"<td>{v}</td>" for v in gap) + f"<td>{r['fermi_ev_nscf']}</td><td>{r['ecutwfc_ry']:g}/{r['ecutrho_ry']:g}</td><td>{r['kmesh_scf']} / {r['kmesh_nscf']}</td><td>{r['nbnd']}</td><td>{r['spilling']}</td></tr>"
        )
    html.append("</table>")
    if failed:
        html.append("<p><b>Not computed:</b> " + "; ".join(f"{k}: {v}" for k, v in failed.items()) + "</p>")
    html.append(f"<img alt='band structures and DOS' style='max-width:100%' src='data:image/png;base64,{base64.b64encode(png.read_bytes()).decode()}'>")
    Path(a.out_html).write_text("\n".join(html))
    print(json.dumps(out, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("setup")
    s.add_argument("--structures", required=True)
    s.add_argument("--library", choices=["efficiency", "precision"], default="efficiency")
    s.add_argument("--ecutwfc", default="sssp")
    s.add_argument("--dual", default="auto")
    s.add_argument("--kspacing", type=float, default=0.15)
    s.add_argument("--nscf-kspacing", type=float, default=0.08)
    s.add_argument("--path-step", type=float, default=0.025)
    s.add_argument("--empty-bands", type=lambda x: int(float(x)), default=8)
    s.add_argument("--occupations", choices=["smearing", "fixed"], default="smearing")
    s.add_argument("--smearing", default="mv")
    s.add_argument("--degauss", type=float, default=0.02)
    s.add_argument("--out-pseudos", required=True)
    s.add_argument("--out-specs", required=True)
    s.add_argument("--out-setup", required=True)
    r = sub.add_parser("run")
    r.add_argument("--spec", required=True)
    r.add_argument("--pseudos", required=True)
    r.add_argument("--np", type=int, default=int(os.environ.get("NPROC", "1")))
    r.add_argument("--out", required=True)
    p = sub.add_parser("report")
    p.add_argument("--setup", required=True)
    p.add_argument("--runs", required=True)
    p.add_argument("--out-json", required=True)
    p.add_argument("--out-png", required=True)
    p.add_argument("--out-bands-csv", required=True)
    p.add_argument("--out-dos-csv", required=True)
    p.add_argument("--out-pdos-csv", required=True)
    p.add_argument("--out-html", required=True)
    a = ap.parse_args()
    {"setup": setup, "run": run, "report": report}[a.cmd](a)


if __name__ == "__main__":
    main()

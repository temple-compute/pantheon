"""Batch trajectory analysis with cpptraj (AmberTools 26).

Subcommands:
  route    check every system folder, stage the valid ones, record the rejected
  analyze  one system: autoimage, RMSD, radius of gyration, RMSF, H-bonds, clustering
  summary  one row per system, a CSV and an HTML report
"""

import argparse
import base64
import csv
import html
import json
import math
import re
import subprocess
import sys
import time
from pathlib import Path

TOPOLOGY_EXT = {".prmtop", ".parm7"}
TRAJ_EXT = {".nc", ".ncdf", ".mdcrd", ".crd", ".x", ".dcd", ".xtc", ".trr"}
REF_EXT = {".rst7", ".ncrst", ".inpcrd", ".pdb"}
SOLVENT = {
    "WAT", "HOH", "TIP3", "TP3", "TIP", "SOL", "OPC", "OP3", "T4E", "TP4", "TP5",
    "SPC", "SPF", "SPG", "PL3", "FB3", "FB4", "O3P",
}
MAX_CLUSTER_FRAMES = 2000
SETTING_KEYS = {"mask", "stride", "cluster_epsilon", "reference"}


def natural_key(p: Path):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", p.name)]


def read_value(path: str) -> str:
    """Parameter files hold a JSON value or a bare string."""
    raw = Path(path).read_text().strip()
    try:
        return json.loads(raw)
    except json.JSONDecodeError:
        return raw


def find_files(folder: Path):
    files = [p for p in folder.iterdir() if p.is_file() and not p.name.startswith(".")]
    tops = [p for p in files if p.suffix.lower() in TOPOLOGY_EXT]
    trajs = sorted((p for p in files if p.suffix.lower() in TRAJ_EXT), key=natural_key)
    refs = [p for p in files if p.suffix.lower() in REF_EXT and p.stem.lower() in ("ref", "reference")]
    return tops, trajs, refs


def cpptraj_frames(top: Path, traj: Path) -> int:
    """Frame count via `cpptraj -tl`; raises with cpptraj's message on a mismatch."""
    r = subprocess.run(
        ["cpptraj", "-p", str(top), "-y", str(traj), "-tl"],
        capture_output=True, text=True, timeout=600, check=False,
    )
    m = re.search(r"Frames:\s*(\d+)", r.stdout)
    if r.returncode or not m:
        err = [ln.strip() for ln in (r.stdout + r.stderr).splitlines() if "rror" in ln]
        msgs = [ln.split("Error:", 1)[1].strip() for ln in err if "Error:" in ln]
        msg = msgs[0] if msgs else ""
        if len(msgs) > 1 and not msg.endswith((".", "!")):
            msg += " " + msgs[1]  # cpptraj wraps long messages over two Error: lines
        msg = msg.replace(str(traj), traj.name)
        raise ValueError(msg or f"cpptraj could not read {traj.name}")
    return int(m.group(1))


# ---------------------------------------------------------------- route
def cmd_route(a):
    r = subprocess.run(["cpptraj", "--defines"], capture_output=True, text=True, check=False)
    print("cpptraj build:", (r.stdout + r.stderr).strip())
    src = Path(a.trajectories)
    staged = Path(a.out)
    staged.mkdir(parents=True, exist_ok=True)
    rejected, accepted = [], []
    for entry in sorted(src.iterdir(), key=natural_key):
        if entry.name.startswith("."):
            continue
        name = entry.name
        if not entry.is_dir():
            rejected.append({"system": name, "reason": "not a folder: put each system in its own folder"})
            continue
        if not re.fullmatch(r"[A-Za-z0-9._-]+", name):
            rejected.append({"system": name, "reason": "folder name may use letters, digits, '.', '_' and '-' only"})
            continue
        tops, trajs, refs = find_files(entry)
        try:
            if len(tops) != 1:
                raise ValueError(f"needs exactly one Amber topology (.prmtop or .parm7), found {len(tops)}")
            if not trajs:
                raise ValueError("no trajectory file (.nc, .ncdf, .mdcrd, .crd, .x, .dcd, .xtc, .trr)")
            settings = {}
            sfile = entry / "settings.json"
            if sfile.exists():
                settings = json.loads(sfile.read_text())
                unknown = set(settings) - SETTING_KEYS
                if unknown:
                    raise ValueError(f"unknown keys in settings.json: {', '.join(sorted(unknown))}")
            frames = {t.name: cpptraj_frames(tops[0], t) for t in trajs}
            if not sum(frames.values()):
                raise ValueError("the trajectories hold no frames")
            masks = system_masks(tops[0])
            fit = settings.get("mask") or (a.mask if a.mask not in ("", "auto") else None) or masks["fit"]
            if not count_selected(masks["solute_parm"], fit):
                raise ValueError(
                    f"mask {fit} selects no atoms; residue numbers count solute residues only"
                    f" (1-{len(masks['resnames'])}), without water and ions"
                )
            ref_name = settings.get("reference") or (refs[0].name if refs else None)
            ref_mode = None
            if ref_name:
                if not (entry / ref_name).is_file():
                    raise ValueError(f"reference {ref_name} not found")
                n = reference_atoms(entry / ref_name)
                if n == masks["atoms"]:
                    ref_mode = "full"
                elif n == masks["solute_atoms"]:
                    ref_mode = "solute"
                else:
                    raise ValueError(
                        f"reference {ref_name} has {n} atoms; it needs all {masks['atoms']} atoms of the"
                        f" topology or the {masks['solute_atoms']} solute atoms, in topology order"
                    )
        except (ValueError, OSError, json.JSONDecodeError, subprocess.TimeoutExpired) as e:
            rejected.append({"system": name, "reason": str(e)})
            continue
        check = {
            "system": name,
            "topology": tops[0].name,
            "trajectories": [t.name for t in trajs],
            "frames": frames,
            "reference": ref_name,
            "reference_mode": ref_mode,
            "settings": settings,
        }
        (staged / name).mkdir(exist_ok=True)
        (staged / name / "check.json").write_text(json.dumps(check, indent=1))
        accepted.append(name)
    route = {"accepted": accepted, "rejected": rejected}
    Path(a.route).parent.mkdir(parents=True, exist_ok=True)
    Path(a.route).write_text(json.dumps(route, indent=1))
    print(json.dumps(route, indent=1))
    if not accepted:
        sys.exit("no valid system: " + "; ".join(f"{r['system']}: {r['reason']}" for r in rejected))


# ---------------------------------------------------------------- masks
def ranges(nums):
    nums = sorted(nums)
    out, start, prev = [], None, None
    for n in nums:
        if start is None:
            start = prev = n
        elif n == prev + 1:
            prev = n
        else:
            out.append(f"{start}-{prev}" if prev > start else str(start))
            start = prev = n
    if start is not None:
        out.append(f"{start}-{prev}" if prev > start else str(start))
    return ",".join(out)


def system_masks(top: Path):
    """Masks for the solute after `strip`, which renumbers the kept residues 1..N.

    `solute_orig` selects the solute in the original topology (for `strip` and the
    reference); every other mask and the residue names use post-strip numbers.
    """
    import parmed

    parm = parmed.load_file(str(top))
    solute, protein, nucleic = [], [], []
    for i, res in enumerate(parm.residues, start=1):
        names = {at.name for at in res.atoms}
        if res.name.strip().upper() in SOLVENT or len(res.atoms) == 1:
            continue  # water and monatomic ions
        solute.append(i)
        new = len(solute)
        if {"N", "CA", "C"} <= names:
            protein.append(new)
        elif "C4'" in names and ("P" in names or "O3'" in names):
            nucleic.append(new)
    if not solute:
        raise ValueError("no solute: every residue looks like water or an ion")
    solute_orig = ":" + ranges(solute)
    if protein:
        fit, kind = f":{ranges(protein)}@CA", "protein C-alpha"
    elif nucleic:
        fit, kind = f":{ranges(nucleic)}@C4'", "nucleic C4'"
    else:
        fit, kind = "!@H=", "solute heavy atoms"
    macro = sorted(protein + nucleic)
    # Rg and H-bonds on protein and nucleic residues when there are any, so lipids
    # and cofactors do not dominate them; otherwise on the whole solute.
    core = f":{ranges(macro)}" if macro else "*"
    return {
        "solute_orig": solute_orig,
        "solute_parm": parm[solute_orig],
        "fit": fit,
        "fit_kind": kind,
        "core": core,
        "core_heavy": f"{core}&!@H=" if macro else "!@H=",
        "core_kind": "protein and nucleic residues" if macro else "solute",
        "atoms": len(parm.atoms),
        "solute_atoms": sum(len(parm.residues[i - 1].atoms) for i in solute),
        "resnames": {n: parm.residues[i - 1].name for n, i in enumerate(solute, start=1)},
    }


def count_selected(parm, mask: str) -> int:
    import parmed

    return sum(1 for _ in parmed.amber.AmberMask(parm, mask).Selected())  # yields atom indices


def reference_atoms(path: Path) -> int:
    import parmed

    if path.suffix.lower() == ".pdb":
        return len(parmed.load_file(str(path)).atoms)
    return parmed.amber.Rst7.open(str(path)).natom


# ---------------------------------------------------------------- analyze
def read_dat(path: Path):
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        rows.append(line.split())
    return rows


def cmd_analyze(a):
    item = Path(a.item)
    name = item.name
    check = json.loads((item / "check.json").read_text())
    src = (Path(a.trajectories) / name).resolve()
    out = Path(a.out)  # the map clone's own slot dir: per_system/<name>/
    out.mkdir(parents=True, exist_ok=True)
    settings = check["settings"]
    stride = int(settings.get("stride", a.stride))
    eps = float(settings.get("cluster_epsilon", a.cluster_epsilon))
    if stride < 1 or eps <= 0:
        raise SystemExit("stride must be >= 1 and cluster_epsilon > 0")
    top = src / check["topology"]
    masks = system_masks(top)
    user_mask = settings.get("mask") or (a.mask if a.mask not in ("", "auto") else None)
    fit = user_mask or masks["fit"]
    fit_atoms = count_selected(masks["solute_parm"], fit)
    if not fit_atoms:  # route checks this too
        raise SystemExit(f"mask {fit} selects no solute atoms")
    used = math.ceil(sum(check["frames"].values()) / stride)
    sieve = math.ceil(used / MAX_CLUSTER_FRAMES) if used > MAX_CLUSTER_FRAMES else 1

    lines = [f"parm {top}"]
    lines += [f"trajin {src / t} 1 last {stride}" for t in check["trajectories"]]
    ref_name = check["reference"]
    if check.get("reference_mode") == "solute":
        # a solute-only reference is read with the solute topology
        masks["solute_parm"].save(str(out / "solute_ref.parm7"), overwrite=True)
        lines.insert(1, f"parm {(out / 'solute_ref.parm7').resolve()} [solu]")  # after the main parm, which trajin uses
        lines.append(f"reference {src / ref_name} parm [solu] [REF]")
    elif ref_name:
        # load only the solute atoms so the reference matches the stripped frames atom for atom
        lines.append(f"reference {src / ref_name} {masks['solute_orig']} [REF]")
    # autoimage takes the box from the topology or the trajectory; cpptraj skips it without one
    lines.append("autoimage")
    lines.append(f"strip !({masks['solute_orig']}) outprefix solute")
    ref_kw = "ref [REF]" if ref_name else "first"
    lines += [
        f"rms RMSD {fit} {ref_kw} out rmsd.dat",
        f"radgyr ROG {masks['core_heavy']} out rog.dat mass nomax",
        f"hbond HB {masks['core']} out hbond_count.dat avgout hbond_avg.dat",
        "average crdset AVG",
        "createcrd CRD",
        "run",
        f"crdaction CRD rms ref AVG {fit}",
        f"crdaction CRD atomicfluct RMSF out rmsf.dat {fit} byres",
        f"cluster C1 crdset CRD hieragglo epsilon {eps} averagelinkage rms {fit}"
        + (f" sieve {sieve} sieveseed 1" if sieve > 1 else "")
        + " summary cluster_summary.dat info cluster_info.dat out cluster_vs_frame.dat"
        + " repout cluster_rep repfmt pdb",
        "run",
        "quit",
    ]
    (out / "cpptraj.in").write_text("\n".join(lines) + "\n")
    t0 = time.time()
    r = subprocess.run(["cpptraj", "-i", "cpptraj.in"], cwd=out, capture_output=True, text=True, check=False)
    (out / "cpptraj.log").write_text(r.stdout + r.stderr)
    if r.returncode or "Error:" in r.stdout:
        err = [ln.strip() for ln in (r.stdout + r.stderr).splitlines() if "rror" in ln]
        raise SystemExit(f"cpptraj failed: {err[0] if err else r.returncode}")
    wall = time.time() - t0
    periodic = "Setup incomplete for [autoimage]" not in r.stdout + r.stderr

    rmsd = [float(x[1]) for x in read_dat(out / "rmsd.dat")]
    rog = [float(x[1]) for x in read_dat(out / "rog.dat")]
    hbc = [float(x[1]) for x in read_dat(out / "hbond_count.dat")]
    rmsf = [(int(float(x[0])), float(x[1])) for x in read_dat(out / "rmsf.dat")]
    hb_avg = [ln.split() for ln in (out / "hbond_avg.dat").read_text().splitlines()[1:] if ln.strip()]
    clusters = [x for x in read_dat(out / "cluster_summary.dat")]
    top_rmsf = sorted(rmsf, key=lambda t: -t[1])[:5]
    result = {
        "system": name,
        "frames_analyzed": len(rmsd),
        "stride": stride,
        "atoms": masks["atoms"],
        "solute_atoms": masks["solute_atoms"],
        "periodic": periodic,
        "fit_mask": fit,
        "fit_atoms": fit_atoms,
        "rg_hbond_atoms": masks["core_kind"],
        "fit_kind": "user mask" if user_mask else masks["fit_kind"],
        "reference": ref_name or "first frame",
        "rmsd_mean_A": round(sum(rmsd) / len(rmsd), 3),
        "rmsd_last_A": round(rmsd[-1], 3),
        "rmsd_max_A": round(max(rmsd), 3),
        "rog_mean_A": round(sum(rog) / len(rog), 3),
        "rog_sd_A": round((sum((x - sum(rog) / len(rog)) ** 2 for x in rog) / len(rog)) ** 0.5, 3),
        "hbonds_mean": round(sum(hbc) / len(hbc), 2),
        "top_rmsf": [
            {"residue": f"{masks['resnames'].get(i, '?')}{i}", "rmsf_A": round(v, 2)} for i, v in top_rmsf
        ],
        "top_hbonds": [
            {"acceptor": h[0], "donor_h": h[1], "donor": h[2], "fraction": round(float(h[4]), 3)}
            for h in hb_avg[:5]
        ],
        "cluster_epsilon_A": eps,
        "cluster_sieve": sieve,
        "clusters": len(clusters),
        "cluster_fractions": [round(float(c[2]), 3) for c in clusters[:5]],
        "cpptraj_seconds": round(wall, 1),
    }
    (out / "result.json").write_text(json.dumps(result, indent=1))
    plot(out, rmsd, rog, rmsf, [int(float(x[1])) for x in read_dat(out / "cluster_vs_frame.dat")], name)
    print(json.dumps(result, indent=1))


def plot(out, rmsd, rog, rmsf, cnum, name):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 2, figsize=(10, 6.5))
    fr = range(1, len(rmsd) + 1)
    xl = "frame (after stride)"
    ax[0, 0].plot(fr, rmsd, lw=0.8)
    ax[0, 0].set(title="RMSD", xlabel=xl, ylabel="Å")
    ax[0, 1].plot(fr, rog, lw=0.8, color="tab:green")
    ax[0, 1].set(title="Radius of gyration", xlabel=xl, ylabel="Å")
    ax[1, 0].bar([r for r, _ in rmsf], [v for _, v in rmsf], color="tab:orange")
    ax[1, 0].set(title="RMSF per residue", xlabel="residue", ylabel="Å")
    ax[1, 1].scatter(range(1, len(cnum) + 1), cnum, s=4, color="tab:purple")
    ax[1, 1].set(title="Cluster per frame (0 = largest)", xlabel=xl, ylabel="cluster")
    fig.suptitle(name)
    fig.tight_layout()
    fig.savefig(out / "analysis.png", dpi=110)
    plt.close(fig)


# ---------------------------------------------------------------- summary
FIELDS = [
    "system", "status", "frames_analyzed", "atoms", "solute_atoms", "periodic", "fit_kind", "fit_mask",
    "reference", "rmsd_mean_A", "rmsd_last_A", "rmsd_max_A", "rog_mean_A", "rog_sd_A", "hbonds_mean",
    "clusters", "largest_cluster_fraction", "most_flexible_residue", "reason",
]


def cmd_summary(a):
    res_dir = Path(a.results)
    route = json.loads(Path(a.route).read_text())
    rows, cards = [], []
    for name in route["accepted"]:
        f = res_dir / name / "result.json"
        if not f.exists():
            rows.append({"system": name, "status": "failed", "reason": f"cpptraj failed or ran out of time and the system was dropped; see the analyze[{name}] log"})
            continue
        r = json.loads(f.read_text())
        row = {k: r.get(k) for k in FIELDS if k in r}
        row.update(
            status="ok",
            largest_cluster_fraction=r["cluster_fractions"][0] if r["cluster_fractions"] else None,
            most_flexible_residue=(
                f"{r['top_rmsf'][0]['residue']} ({r['top_rmsf'][0]['rmsf_A']} Å)" if r["top_rmsf"] else None
            ),
        )
        rows.append(row)
        png = res_dir / name / "analysis.png"
        img = base64.b64encode(png.read_bytes()).decode() if png.exists() else ""
        hb = "".join(
            f"<li>{html.escape(h['acceptor'])} ← {html.escape(h['donor'])}: {h['fraction']:.0%}</li>"
            for h in r["top_hbonds"]
        )
        cards.append(
            f"<h2>{html.escape(name)}</h2><p>{r['frames_analyzed']} frames, fit on {html.escape(r['fit_kind'])}"
            f" (<code>{html.escape(r['fit_mask'])}</code>), reference {html.escape(r['reference'])}. "
            f"RMSD mean {r['rmsd_mean_A']} Å, last {r['rmsd_last_A']} Å; Rg {r['rog_mean_A']} ± {r['rog_sd_A']} Å; "
            f"{r['hbonds_mean']} solute H-bonds per frame; {r['clusters']} clusters at "
            f"{r['cluster_epsilon_A']} Å.</p><p>Most persistent H-bonds:</p><ul>{hb}</ul>"
            + (f'<img src="data:image/png;base64,{img}" style="max-width:100%">' if img else "")
        )
    for rej in route["rejected"]:
        rows.append({"system": rej["system"], "status": "rejected", "reason": rej["reason"]})
    Path(a.out_csv).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        for row in rows:
            w.writerow({k: row.get(k, "") for k in FIELDS})
    cols = ["system", "status", "frames_analyzed", "rmsd_mean_A", "rog_mean_A", "hbonds_mean", "clusters", "reason"]
    table = "<tr>" + "".join(f"<th>{c}</th>" for c in cols) + "</tr>" + "".join(
        "<tr>" + "".join(f"<td>{html.escape(str(r.get(c, '') or ''))}</td>" for c in cols) + "</tr>" for r in rows
    )
    Path(a.out_html).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out_html).write_text(
        "<!doctype html><meta charset=utf-8><title>cpptraj batch analysis</title>"
        "<style>body{font-family:sans-serif;max-width:1100px;margin:2em auto}"
        "td,th{border:1px solid #ccc;padding:4px 8px}table{border-collapse:collapse}</style>"
        f"<h1>cpptraj batch analysis</h1><table>{table}</table>{''.join(cards)}"
    )
    print(Path(a.out_csv).read_text())


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("route")
    r.add_argument("--trajectories", required=True)
    r.add_argument("--mask", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--route", required=True)
    z = sub.add_parser("analyze")
    z.add_argument("--item", required=True)
    z.add_argument("--trajectories", required=True)
    z.add_argument("--mask", required=True)
    z.add_argument("--stride", required=True)
    z.add_argument("--cluster-epsilon", required=True)
    z.add_argument("--out", required=True)
    s = sub.add_parser("summary")
    s.add_argument("--results", required=True)
    s.add_argument("--route", required=True)
    s.add_argument("--out-csv", required=True)
    s.add_argument("--out-html", required=True)
    a = ap.parse_args()
    if a.cmd in ("route", "analyze"):
        a.mask = str(read_value(a.mask)) if Path(a.mask).is_file() else a.mask
    if a.cmd == "analyze":
        a.stride = int(read_value(a.stride)) if Path(a.stride).is_file() else int(a.stride)
        a.cluster_epsilon = (
            float(read_value(a.cluster_epsilon)) if Path(a.cluster_epsilon).is_file() else float(a.cluster_epsilon)
        )
    {"route": cmd_route, "analyze": cmd_analyze, "summary": cmd_summary}[a.cmd](a)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Relax a solvated system and run NVT molecular dynamics with OrbMol-v2.

OrbMol-v2 (orb-models, Orbital, Apache-2.0) is a conservative potential
trained on OMol25 and OPoly26 at the ωB97M-V/def2-TZVPD level, with learned
charges and long-range electrostatics (particle mesh Ewald in periodic
cells). It needs the total charge and spin multiplicity, which prepare.py
writes into the extended XYZ header (atoms.info).

Usage:
    orbmol.py relax --structure system.xyz --steps 200 --fmax 0.05 --out relaxed.xyz
    orbmol.py md --structure relaxed.xyz --temperature 340 --timestep 0.5 \
        --steps 20000 --save-every 200 --traj trajectory.xyz --thermo thermo.csv \
        --summary md_summary.json
    orbmol.py --selftest
"""

import argparse
import csv
import json
import os
import shutil
import sys
import sysconfig
import time
from pathlib import Path

MODEL = "orbmol-v2"
THERMO_FIELDS = ["step", "time_ps", "epot_eV", "ekin_eV", "etot_eV", "temperature_K"]

# torch.compile (orb-models compiles its PME setup, and the model itself on
# GPU) builds C against Python.h; a system Python without headers fails, so
# fall back to eager mode there. Must be set before torch is imported.
COMPILE = Path(sysconfig.get_paths()["include"], "Python.h").exists()
if not COMPILE:
    os.environ["TORCHDYNAMO_DISABLE"] = "1"


def ns_per_day(steps: int, timestep_fs: float, wall_s: float) -> float:
    """Simulated nanoseconds per wall-clock day."""
    return steps * timestep_fs * 1e-6 / (wall_s / 86400) if wall_s > 0 else 0.0


def load(path: Path):
    """Read the extended XYZ from prepare.py and attach OrbMol-v2."""
    import torch
    from ase.io import read
    from orb_models.forcefield import pretrained
    from orb_models.forcefield.inference.calculator import ORBCalculator

    atoms = read(path)
    # extxyz reads them back as numpy ints, which orb-models rejects.
    atoms.info["charge"] = int(atoms.info.get("charge", 0))
    atoms.info["spin"] = int(atoms.info.get("spin", 1))
    device = "cuda" if torch.cuda.is_available() else "cpu"
    if device == "cpu" and shutil.which("nvidia-smi"):
        # A torch build the driver can't run would grind on CPU until walltime.
        raise RuntimeError("an NVIDIA GPU is present but torch cannot use it (CUDA driver/wheel mismatch)")
    model, adapter = pretrained.orbmol_v2(device=device, compile=COMPILE)
    atoms.calc = ORBCalculator(model, atoms_adapter=adapter, device=device)
    print(f"OrbMol {MODEL} device={device} compile={COMPILE} atoms={len(atoms)} "
          f"charge={atoms.info['charge']} spin={atoms.info['spin']}", flush=True)
    return atoms, device


def relax(args: argparse.Namespace) -> None:
    """FIRE on the positions; the cell stays fixed (NVT follows)."""
    from ase.optimize import FIRE

    atoms, _ = load(args.structure)
    e0 = atoms.get_potential_energy()
    if args.steps > 0:
        converged = FIRE(atoms, logfile="-").run(fmax=args.fmax, steps=int(args.steps))
        print(f"relax: E {e0:.4f} -> {atoms.get_potential_energy():.4f} eV, converged={converged}")
    else:
        print("relax: skipped (steps = 0)")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    atoms.write(args.out, format="extxyz")  # keeps cell, pbc, charge and spin


def md(args: argparse.Namespace) -> None:
    """Langevin NVT; writes the trajectory, a thermo table and a speed summary."""
    import numpy as np
    import torch
    from ase import units
    from ase.md.langevin import Langevin
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution

    atoms, device = load(args.structure)
    atoms.get_forces()  # warm-up: compilation happens here, outside the timed loop

    rng = np.random.default_rng(int(args.seed))
    MaxwellBoltzmannDistribution(atoms, temperature_K=args.temperature, rng=rng)
    dyn = Langevin(atoms, timestep=args.timestep * units.fs, temperature_K=args.temperature,
                   friction=args.friction / units.fs, rng=rng)

    for p in (args.traj, args.thermo, args.summary):
        p.parent.mkdir(parents=True, exist_ok=True)
    args.traj.unlink(missing_ok=True)
    every = max(1, int(args.save_every))
    with args.thermo.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(THERMO_FIELDS)

        def record() -> None:
            epot, ekin = atoms.get_potential_energy(), atoms.get_kinetic_energy()
            step = dyn.nsteps
            writer.writerow([step, f"{step * args.timestep / 1000:.4f}", f"{epot:.5f}",
                             f"{ekin:.5f}", f"{epot + ekin:.5f}", f"{atoms.get_temperature():.2f}"])
            fh.flush()
            # Positions only: velocities and forces would triple the file.
            atoms.write(args.traj, format="extxyz", append=True,
                        columns=["symbols", "positions"], write_results=False)
            print(f"step {step}: T={atoms.get_temperature():.1f} K Etot={epot + ekin:.4f} eV", flush=True)

        dyn.attach(record, interval=every)
        t0 = time.perf_counter()
        dyn.run(int(args.steps))
        wall = time.perf_counter() - t0

    summary = {
        "model": MODEL,
        "device": torch.cuda.get_device_name() if device == "cuda" else "cpu",
        "torch_compile": COMPILE,
        "atoms": len(atoms),
        "charge": atoms.info["charge"],
        "steps": int(args.steps),
        "timestep_fs": args.timestep,
        "temperature_K": args.temperature,
        "simulated_ps": int(args.steps) * args.timestep / 1000,
        "wall_s": round(wall, 2),
        "s_per_step": round(wall / max(1, int(args.steps)), 4),
        "ns_per_day": round(ns_per_day(int(args.steps), args.timestep, wall), 4),
    }
    args.summary.write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary))


def _selftest() -> None:
    """The pure helpers, without orb-models or a GPU."""
    assert abs(ns_per_day(1000, 1.0, 86.4) - 1.0) < 1e-9  # 1 ps in 86.4 s = 1 ns/day
    assert ns_per_day(10, 0.5, 0) == 0.0
    assert COMPILE or os.environ.get("TORCHDYNAMO_DISABLE") == "1"
    print(f"orbmol.py selftest: OK (torch.compile {'on' if COMPILE else 'off: no Python.h'})")


def main(argv: list[str] | None = None) -> int:
    if argv is None and sys.argv[1:] == ["--selftest"]:
        _selftest()
        return 0
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    sub = parser.add_subparsers(dest="cmd", required=True)
    for name in ("relax", "md"):
        p = sub.add_parser(name)
        p.add_argument("--structure", type=Path, required=True)
        p.add_argument("--steps", type=float, required=True)
    r = sub.choices["relax"]
    r.add_argument("--fmax", type=float, default=0.05)
    r.add_argument("--out", type=Path, required=True)
    m = sub.choices["md"]
    m.add_argument("--temperature", type=float, default=340)
    m.add_argument("--timestep", type=float, default=0.5, help="fs")
    m.add_argument("--friction", type=float, default=0.01, help="1/fs")
    m.add_argument("--save-every", type=float, default=200)
    m.add_argument("--seed", type=float, default=0)
    m.add_argument("--traj", type=Path, required=True)
    m.add_argument("--thermo", type=Path, required=True)
    m.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args(argv)
    {"relax": relax, "md": md}[args.cmd](args)
    return 0


if __name__ == "__main__":
    sys.exit(main())

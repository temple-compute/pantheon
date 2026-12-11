#!/usr/bin/env python3
"""
Stage 1 (prepare): protonate a peptide and solvate it in a periodic water box.

PDBFixer drops heteroatoms (crystal waters, ligands), adds missing heavy atoms
and hydrogens at pH 7; OpenMM's Modeller then builds a cubic TIP3P box with
`padding` Å of water around the peptide and Na+/Cl- to neutralise it. TIP3P
only gives the starting water geometry: the MD uses OrbMol for every atom.

Writes ``system.xyz`` (extended XYZ with the cell, pbc and total charge/spin in
the comment line, which ASE reads back into atoms.info) and ``protein.pdb``
(the protonated peptide in the same atom order as the first atoms of
system.xyz, at the same coordinates). The heavy atoms of protein.pdb are the
input structure, so it is the reference for RMSD and native contacts.

Usage:
    prepare.py --pdb 5awl.pdb --padding 8 --system system.xyz --protein protein.pdb
    prepare.py --selftest
"""

import argparse
import sys
import tempfile
from pathlib import Path

SOLVENT = {"HOH", "NA", "CL"}


def build(pdb: Path, padding: float, system: Path, protein: Path) -> dict:
    """Protonate and solvate *pdb*; returns a short summary."""
    import numpy as np
    from ase import Atoms
    from openmm import NonbondedForce, unit
    from openmm.app import ForceField, Modeller, PDBFile
    from pdbfixer import PDBFixer

    fixer = PDBFixer(filename=str(pdb))
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingResidues()
    fixer.missingResidues = {}  # only fill atoms; never invent missing loops
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.0)

    ff = ForceField("amber14-all.xml", "amber14/tip3p.xml")
    model = Modeller(fixer.topology, fixer.positions)
    model.addSolvent(ff, padding=padding * unit.angstrom, boxShape="cube",
                     positiveIon="Na+", negativeIon="Cl-", neutralize=True)

    # Total charge from the force field's partial charges: OrbMol needs it.
    nb = next(f for f in ff.createSystem(model.topology).getForces() if isinstance(f, NonbondedForce))
    charge = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                 for i in range(nb.getNumParticles()))

    pos = np.array(model.positions.value_in_unit(unit.angstrom))
    cell = np.array(model.topology.getPeriodicBoxVectors().value_in_unit(unit.angstrom))
    atoms = Atoms([a.element.symbol for a in model.topology.atoms()], positions=pos, cell=cell, pbc=True)
    atoms.info["charge"] = round(charge)
    atoms.info["spin"] = 1  # closed-shell peptide, water and monovalent ions
    system.parent.mkdir(parents=True, exist_ok=True)
    atoms.write(system, format="extxyz")

    waters = sum(1 for r in model.topology.residues() if r.name == "HOH")
    # Solvent is appended after the peptide, so deleting it keeps the order.
    model.delete([r for r in model.topology.residues() if r.name in SOLVENT])
    protein.parent.mkdir(parents=True, exist_ok=True)
    with protein.open("w") as fh:
        PDBFile.writeFile(model.topology, model.positions, fh)
    n_prot = model.topology.getNumAtoms()
    return {"atoms": len(atoms), "peptide_atoms": n_prot, "residues": model.topology.getNumResidues(),
            "waters": waters, "charge": atoms.info["charge"], "box_A": round(float(cell[0, 0]), 2)}


def _selftest() -> None:
    """Solvate the example (CLN025, net charge -2) and check the files agree."""
    try:
        from openmm.app import PDBFile  # noqa: F401
    except ImportError:
        print("prepare.py selftest: SKIPPED (openmm not installed)")
        return
    from ase.io import read

    example = Path(__file__).resolve().parents[1] / "examples/5awl.pdb"
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        info = build(example, 5.0, d / "s.xyz", d / "p.pdb")
        sysat, prot = read(d / "s.xyz"), read(d / "p.pdb")
        assert sysat.info["charge"] == 0 and sysat.info["spin"] == 1, sysat.info
        assert all(sysat.pbc) and sysat.cell.lengths().min() > 10, sysat.cell
        assert len(prot) == info["peptide_atoms"] == 166 and info["residues"] == 10, info
        assert sysat.get_chemical_symbols().count("Na") == 2 and info["waters"] > 50, info
        assert (sysat.symbols[: len(prot)] == prot.symbols).all()
        assert abs(sysat.positions[: len(prot)] - prot.positions).max() < 1e-2
    print("prepare.py selftest: OK", info)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("--pdb", type=Path)
    parser.add_argument("--padding", type=float, default=8.0, help="Å of water around the peptide")
    parser.add_argument("--system", type=Path)
    parser.add_argument("--protein", type=Path)
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args(argv)
    if args.selftest:
        _selftest()
        return 0
    if not (args.pdb and args.system and args.protein):
        parser.error("--pdb, --system and --protein are required")
    print("prepare.py:", build(args.pdb, args.padding, args.system, args.protein))
    return 0


if __name__ == "__main__":
    sys.exit(main())

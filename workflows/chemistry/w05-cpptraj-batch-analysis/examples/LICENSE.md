The example trajectories in `trajectories/` were generated for this workflow
and are dedicated to the public domain under CC0 1.0
(https://creativecommons.org/publicdomain/zero/1.0/).

They start from the first model of three Protein Data Bank entries, which are
themselves free of copyright (CC0 1.0, https://www.rcsb.org/pages/usage-policy):
1L2Y (Trp-cage TC5b), 1LE1 (tryptophan zipper 2) and 1UAO (chignolin).
Topologies were built with AmberTools 26 (pdb4amber, tleap) and the
trajectories were run with OpenMM 8.6:

- `trpcage/` and `trpzip2/`: ff14SBonlysc with mbondi3 radii in GBn2 implicit
  solvent, 300 K Langevin, 2 fs with bonds to hydrogen constrained.
- `chignolin/`: ff19SB in a truncated octahedron of OPC water with Na+
  counter-ions, PME, Monte Carlo barostat at 1 bar and 300 K, 2 fs.
- `mismatch/`: a Trp-cage trajectory next to the tryptophan zipper topology, to
  show how the workflow reports a system it cannot read.
- `wrong-mask/`: the tryptophan zipper again with a `settings.json` whose mask
  selects no atoms, to show how a bad mask is reported before any analysis.
- `two-chains/`: the Trp-cage and tryptophan zipper trajectories joined frame
  by frame into one topology, Trp-cage first, then one Na+ ion, then the
  zipper 22 Å away, so an ion sits between two chains in residue order. It is
  not a simulation of the pair: the chains move independently. It checks that
  masks and residue labels follow the numbering left after water and ions are
  stripped (32 C-alpha atoms, zipper residues 21-32).

The example runs in `runs/` are taken from the dataset "Molecular dynamics
simulation primer for: Introduction to atomistic modeling and simulation of
biomolecular systems" (Zenodo record 7987081, https://zenodo.org/records/7987081, DOI 10.25338/B8K05N),
dedicated to the public domain under CC0 1.0
(https://creativecommons.org/publicdomain/zero/1.0/). It is a KcsA potassium
channel (PDB 1K4C) in a POPC bilayer with 0.15 M KCl, built with CHARMM-GUI
and run with NAMD 2.14 (GPU-offload, multicore CUDA build) using CHARMM36m and
C36 lipid parameters and TIP3P water.

Changes made for this workflow:

- `kcsa-equilibration/`: the NAMD logs of equilibration steps 6.2 to 6.6.
- `kcsa-production/`: the NAMD logs of the first 20 production segments
  (1 ns each), plus the C-alpha atoms of the protein for the matching frames
  (one per ns) of the dataset's combined, wrapped trajectory, written as
  `kcsa_ca.dcd` with `kcsa_ca.pdb` as topology.
- In every log, the host name, user name, working directory and the build
  line's author and host are replaced by placeholders; the logs are then
  gzipped. Nothing else is changed.

No CHARMM parameter or topology files are included.

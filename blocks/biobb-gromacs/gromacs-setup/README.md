AMBER99SB-ILDN force field, SPC/E water, 1.0 nm padding. Sodium or chloride ions bring the net charge to zero.

Connect its inputs by hand after you add it.

Runs `pdb2gmx`, `editconf`, `solvate`, `grompp` and `genion` from biobb_gromacs. Packages: `biobb_gromacs==5.2.1`, `biobb_analysis==5.2.1`, `gromacs==2026.0`.

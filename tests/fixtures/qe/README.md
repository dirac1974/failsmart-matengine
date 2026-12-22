# Real pw.x output

`si_pbesol_bands.out` is the unedited output of a run made on 2026-12-22 on a GitHub-hosted runner
(workflow `qe-controls`, run 51027753284, job `si`, step folder `mp-149_pbesol_nosoc`). `si_pbesol_bands.in` is its input.

- Program: Quantum ESPRESSO pw.x 7.6, conda-forge build `mpi_openmpi_hdb26816_104`, 4 MPI ranks, 4 k-point pools.
- Calculation: self-consistent, PBEsol, no spin-orbit coupling, 12 x 12 x 12 k-points, 8 bands (4 occupied), 36 Ry.
- Structure: experimental silicon, Crystallography Open Database 2104737, not relaxed.
- Pseudopotential: PseudoDojo v0.4 standard scalar-relativistic PBEsol `Si.upf`; its MD5 is printed in the output.

The gap it states (0.46 eV) is a semilocal gap. It is far below the measured 1.12 eV and is used only to test the parser.

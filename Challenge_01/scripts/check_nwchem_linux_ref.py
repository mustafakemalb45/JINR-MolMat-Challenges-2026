#!/usr/bin/env python3
"""
Challenge 01 — NWChem Reference Check Script (Linux / WSL2)
===========================================================
Preserved for Linux / WSL2 / HPC execution where `nwchem` and `mpirun` are available.
On native Windows without WSL2, NWChem has no official conda-forge win-64 package
and is documented as BLOCKED in CHALLENGE_TRACKER.md.
"""

import shutil
import numpy as np
from ase.build import molecule
from ase.calculators.nwchem import NWChem

nprocs = 2
print(f"=== NWChem (B3LYP/6-31G*, np={nprocs}) Smoke Test ===")
if not shutil.which("nwchem"):
    raise SystemExit(
        "BLOCKED: `nwchem` binary not found in PATH. "
        "Install on Linux/WSL2 via `conda install -c conda-forge nwchem`."
    )

atoms = molecule("H2O")
atoms.pbc = False
atoms.calc = NWChem(
    label="check_nwchem_h2o",
    theory="dft",
    basis="6-31G*",
    dft={"xc": "b3lyp", "mult": 1},
    command=f"mpirun -np {nprocs} nwchem PREFIX.nwi > PREFIX.nwo",
)
energy = atoms.get_potential_energy()
forces = atoms.get_forces()
print("Status             : PASS")
print(f"Total Energy (H2O) : {energy:.6f} eV")
print(f"Max Force Component: {np.abs(forces).max():.6f} eV/A")

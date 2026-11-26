#!/usr/bin/env python3
"""
Challenge 02 — Gas-Phase Ethane Combustion Enthalpy via NWChem (Linux / WSL2 Reference Script)
==============================================================================================
Reaction: C2H6(g) + 7/2 O2(g) -> 2 CO2(g) + 3 H2O(g)
Adapted from official exercise_02/nwchem-ase/methane_combustion_nwchem.py.
Status on native Windows without WSL2: BLOCKED (no official win-64 binary).
The exact same DFT functional and basis set (B3LYP/6-311++G**) is executed natively via
ethane_combustion_pyscf.py. Run this script directly on Linux/WSL2 with `conda install -c conda-forge nwchem`.
"""

import shutil
from pathlib import Path
from ase.build import molecule
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.thermochemistry import IdealGasThermo
from ase.units import kJ, mol, invcm
from ase.calculators.nwchem import NWChem

if not shutil.which("nwchem"):
    raise SystemExit("BLOCKED: `nwchem` not available on native Windows. Run on Linux/WSL2.")

xc_func = "b3lyp"
basis_set = "6-311++G**"
nprocs = 6
nwchem_cmd = f"mpirun -np {nprocs} nwchem PREFIX.nwi > PREFIX.nwo"


def make_nwchem_calc(label, is_triplet=False):
    dft_block = {
        "xc": xc_func,
        "mult": 3 if is_triplet else 1,
        "grid": "fine",
        "convergence": {"energy": 1e-8, "density": 1e-6, "gradient": 5e-6},
    }
    if is_triplet:
        dft_block["odft"] = None
    return NWChem(label=label, theory="dft", basis=basis_set, dft=dft_block, command=nwchem_cmd)


specs = {
    "C2H6": ("nonlinear", 6, False),
    "O2":   ("linear",    2, True),
    "CO2":  ("linear",    2, False),
    "H2O":  ("nonlinear", 2, False),
}

results = {}
for name, (geom, sym, is_triplet) in specs.items():
    atoms = molecule(name)
    atoms.pbc = False
    atoms.calc = make_nwchem_calc(f"nwchem_opt_{name}", is_triplet=is_triplet)
    opt = BFGS(atoms, logfile=None)
    opt.run(fmax=0.001)
    e_opt = atoms.get_potential_energy()

    vib_dir = Path(f"vib_nwchem_{name}")
    if vib_dir.exists():
        shutil.rmtree(vib_dir)
    atoms.calc = make_nwchem_calc(f"nwchem_vib_{name}", is_triplet=is_triplet)
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
    from ase.units import invcm
    from hessian_eckart import analyze_hessian_eckart

    vib = Vibrations(atoms, name=str(vib_dir), delta=0.01)
    vib.run()
    H_cart = vib.get_vibrations().get_hessian_2d()
    vib.clean()
    if vib_dir.exists():
        shutil.rmtree(vib_dir)

    eck = analyze_hessian_eckart(atoms, H_cart)
    internal = [f * invcm for f in eck["internal_projected_frequencies_cm1"] if f > 0.0]
    zpe = 0.5 * sum(internal)
    thermo = IdealGasThermo(
        vib_energies=internal, potentialenergy=e_opt, atoms=atoms,
        geometry=geom, symmetrynumber=sym, spin=1 if is_triplet else 0,
    )
    h_298 = thermo.get_enthalpy(temperature=298.15, verbose=False)
    results[name] = {"e_opt": e_opt, "zpe": zpe, "h_298": h_298}

dE_elec = (2.0 * results["CO2"]["e_opt"] + 3.0 * results["H2O"]["e_opt"]) - (results["C2H6"]["e_opt"] + 3.5 * results["O2"]["e_opt"])
dZPE = (2.0 * results["CO2"]["zpe"] + 3.0 * results["H2O"]["zpe"]) - (results["C2H6"]["zpe"] + 3.5 * results["O2"]["zpe"])
dH_298 = (2.0 * results["CO2"]["h_298"] + 3.0 * results["H2O"]["h_298"]) - (results["C2H6"]["h_298"] + 3.5 * results["O2"]["h_298"])
print(f"NWChem {xc_func.upper()}/{basis_set} Ethane dcH_298K = {dH_298 / (kJ / mol):.2f} kJ/mol [Ref: -1428.70 kJ/mol]")

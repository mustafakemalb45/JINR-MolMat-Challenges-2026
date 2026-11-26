#!/usr/bin/env python3
"""
Challenge 02 — Gas-Phase Ethane Combustion Enthalpy via GFN2-xTB
================================================================
Reaction: C2H6(g) + 7/2 O2(g) -> 2 CO2(g) + 3 H2O(g)
Official NIST reference (LHV, 298.15 K): -1428.70 kJ/mol (-14.807 eV, -341.47 kcal/mol)
Adapted from official exercise_02/gfn2-xtb-ase/methane_combustion_xtb.py.
"""

import json
import shutil
import time
from pathlib import Path

import numpy as np
import ase
from ase.build import molecule
from ase.io import write
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.thermochemistry import IdealGasThermo
from ase.units import kJ, mol, kcal, invcm
from xtb.ase.calculator import XTB

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_xtb"
GEOM_DIR.mkdir(parents=True, exist_ok=True)

METHOD = "GFN2-xTB"
EXPT_DC_H = -1428.70  # kJ/mol


def relax_molecule(name, uhf=0, fmax=5e-4):
    atoms = molecule(name)
    atoms.pbc = False
    # xtb-python's ASE XTB calculator reads initial_magnetic_moments rather than uhf=
    if uhf == 2 and len(atoms) == 2:
        atoms.set_initial_magnetic_moments([1.0, 1.0])
    else:
        atoms.set_initial_magnetic_moments([0.0] * len(atoms))
    atoms.calc = XTB(method=METHOD)
    opt = BFGS(atoms, logfile=None)
    opt.run(fmax=fmax)
    e_opt = float(atoms.get_potential_energy())
    f_res = float(np.abs(atoms.get_forces()).max())
    write(GEOM_DIR / f"{name}_xtb_opt.xyz", atoms)
    return atoms, e_opt, opt.nsteps, f_res


def analyze_vibrations(name, atoms, e_pot, geometry, symmetrynumber, spin=0):
    import sys
    sys.path.insert(0, str(BASE_DIR.parent))
    from hessian_eckart import analyze_hessian_eckart, xtb_cli_cartesian_hessian

    # Use standalone xtb CLI --hess + Eckart projection to avoid the xtb-python 22.1
    # coordinate-plane gradient asymmetry bug on symmetric x=0 / y=0 geometries.
    uhf = 2 if spin == 1 else 0
    H_cart = xtb_cli_cartesian_hessian(atoms, uhf=uhf, gfn=2)
    eck = analyze_hessian_eckart(atoms, H_cart)
    freqs_cm1 = eck["internal_projected_frequencies_cm1"]
    n_imag = eck["n_imag_internal_genuine"]
    internal = [f * invcm for f in freqs_cm1 if f > 0.0]
    zpe = 0.5 * float(np.sum(internal))

    thermo = IdealGasThermo(
        vib_energies=internal,
        potentialenergy=e_pot,
        atoms=atoms,
        geometry=geometry,
        symmetrynumber=symmetrynumber,
        spin=spin,
    )
    h_298 = float(thermo.get_enthalpy(temperature=298.15, verbose=False))
    return freqs_cm1, zpe, h_298, n_imag


def main():
    t0 = time.perf_counter()
    print("=== Challenge 02: Ethane Combustion Enthalpy (GFN2-xTB) ===")
    print("Reaction           : C2H6(g) + 3.5 O2(g) -> 2 CO2(g) + 3 H2O(g)")
    print("Spin Treatment     : Restricted closed-shell (uhf=0) except triplet O2 (uhf=2)")

    specs = {
        "C2H6": ("nonlinear", 6, 0, 0),
        "O2":   ("linear",    2, 2, 1),
        "CO2":  ("linear",    2, 0, 0),
        "H2O":  ("nonlinear", 2, 0, 0),
    }

    results = {}
    summary_species = {}
    for name, (geom, sym, uhf, spin) in specs.items():
        atoms, e_opt, steps, f_res = relax_molecule(name, uhf=uhf, fmax=5e-4)
        freqs, zpe, h_298, n_imag = analyze_vibrations(name, atoms, e_opt, geom, sym, spin=spin)
        results[name] = {"atoms": atoms, "e_opt": e_opt, "zpe": zpe, "h_298": h_298}
        summary_species[name] = {
            "formula": atoms.get_chemical_formula(),
            "n_atoms": len(atoms),
            "geometry": geom,
            "symmetry_number": sym,
            "uhf": uhf,
            "multiplicity": 2 * spin + 1,
            "bfgs_steps": steps,
            "max_residual_force_eV_A": f_res,
            "E_elec_eV": e_opt,
            "ZPE_eV": zpe,
            "H_298K_eV": h_298,
            "H_thermal_eV": h_298 - (e_opt + zpe),
            "n_imaginary_modes": n_imag,
            "frequencies_cm1": [round(x, 2) for x in freqs],
        }
        state = "triplet" if uhf == 2 else "singlet"
        print(f"[{name:<4} ({state:<7})] steps={steps:<2} | fmax={f_res:.2e} | E_opt={e_opt:11.6f} eV | ZPE={zpe:.4f} eV | n_imag={n_imag}")

    bonds = {
        "C-C_in_C2H6_A": round(float(results["C2H6"]["atoms"].get_distance(0, 1)), 4),
        "C-H_in_C2H6_A": round(float(results["C2H6"]["atoms"].get_distance(0, 2)), 4),
        "O=O_in_O2_A":   round(float(results["O2"]["atoms"].get_distance(0, 1)), 4),
        "C=O_in_CO2_A":  round(float(results["CO2"]["atoms"].get_distance(0, 1)), 4),
        "O-H_in_H2O_A":  round(float(results["H2O"]["atoms"].get_distance(0, 1)), 4),
    }

    dE_elec = (2.0 * results["CO2"]["e_opt"] + 3.0 * results["H2O"]["e_opt"]) - (results["C2H6"]["e_opt"] + 3.5 * results["O2"]["e_opt"])
    dZPE = (2.0 * results["CO2"]["zpe"] + 3.0 * results["H2O"]["zpe"]) - (results["C2H6"]["zpe"] + 3.5 * results["O2"]["zpe"])
    dE_0K = dE_elec + dZPE
    dH_298 = (2.0 * results["CO2"]["h_298"] + 3.0 * results["H2O"]["h_298"]) - (results["C2H6"]["h_298"] + 3.5 * results["O2"]["h_298"])
    dH_therm = dH_298 - dE_0K

    to_kj = lambda e: float(e / (kJ / mol))
    to_kcal = lambda e: float(e / (kcal / mol))
    dH_kj = to_kj(dH_298)
    abs_err = dH_kj - EXPT_DC_H
    rel_err = 100.0 * abs_err / abs(EXPT_DC_H)

    print("\n=== Gas-Phase Ethane Combustion Summary (GFN2-xTB) ===")
    print(f"Electronic dE_rxn  : {dE_elec:9.4f} eV  ({to_kj(dE_elec):9.2f} kJ/mol)")
    print(f"Zero-Point dZPE    : {dZPE:+9.4f} eV  ({to_kj(dZPE):+9.2f} kJ/mol)")
    print(f"ZPE-Corr dE_0K     : {dE_0K:9.4f} eV  ({to_kj(dE_0K):9.2f} kJ/mol)")
    print(f"Thermal dH_therm   : {dH_therm:+9.4f} eV  ({to_kj(dH_therm):+9.2f} kJ/mol)")
    print(f"Enthalpy dcH_298K  : {dH_298:9.4f} eV  ({dH_kj:9.2f} kJ/mol)  [Expt ref: {EXPT_DC_H:.2f} kJ/mol]")
    print(f"Error vs. NIST     : {abs_err:+9.2f} kJ/mol ({rel_err:+.2f}%)")

    payload = {
        "challenge": "Challenge_02",
        "method": "GFN2-xTB",
        "versions": {"ase": ase.__version__, "xtb_python": "22.1", "xtb": "6.7.1"},
        "reaction": "C2H6(g) + 3.5 O2(g) -> 2 CO2(g) + 3 H2O(g)",
        "species": summary_species,
        "bond_lengths": bonds,
        "energetics": {
            "dE_elec_eV": dE_elec,
            "dE_elec_kJ_mol": to_kj(dE_elec),
            "dZPE_eV": dZPE,
            "dZPE_kJ_mol": to_kj(dZPE),
            "dE_0K_eV": dE_0K,
            "dE_0K_kJ_mol": to_kj(dE_0K),
            "dH_therm_eV": dH_therm,
            "dH_therm_kJ_mol": to_kj(dH_therm),
            "dcH_298K_eV": dH_298,
            "dcH_298K_kJ_mol": dH_kj,
            "dcH_298K_kcal_mol": to_kcal(dH_298),
            "expt_ref_kJ_mol": EXPT_DC_H,
            "abs_error_kJ_mol": abs_err,
            "rel_error_pct": rel_err,
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_json = OUT_DIR / "ethane_combustion_xtb.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved structured results to: {out_json} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

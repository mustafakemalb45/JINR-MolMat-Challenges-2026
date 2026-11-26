#!/usr/bin/env python3
"""
Challenge 03 — Gas-Phase Propene Hydrogenation Enthalpy via GFN2-xTB
====================================================================
Reaction: C3H6(g, propene) + H2(g) -> C3H8(g, propane)
Official NIST reference (298.15 K): -125.11 kJ/mol (-1.2967 eV, -29.90 kcal/mol)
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

EXPT_DH_KJ = -125.11


def get_cc_bonds(atoms):
    c_idx = [i for i, s in enumerate(atoms.get_chemical_symbols()) if s == "C"]
    dists = []
    for i in range(len(c_idx)):
        for j in range(i + 1, len(c_idx)):
            d = float(atoms.get_distance(c_idx[i], c_idx[j]))
            if d < 1.8:
                dists.append(round(d, 4))
    return sorted(dists)


def main():
    t0 = time.perf_counter()
    print("=== Challenge 03: Propene Hydrogenation Enthalpy (GFN2-xTB) ===")
    print("Reaction           : C3H6(g, propene) + H2(g) -> C3H8(g, propane)")

    specs = {
        "H2":   ("H2",      "linear",    2),
        "C3H6": ("C3H6_Cs", "nonlinear", 1),
        "C3H8": ("C3H8",    "nonlinear", 2),
    }

    results = {}
    summary_species = {}
    for label, (g2_name, geom, sym) in specs.items():
        atoms = molecule(g2_name)
        atoms.pbc = False
        atoms.calc = XTB(method="GFN2-xTB")
        opt = BFGS(atoms, logfile=None)
        opt.run(fmax=5e-4)
        e_opt = float(atoms.get_potential_energy())
        f_res = float(np.abs(atoms.get_forces()).max())
        write(GEOM_DIR / f"{label}_xtb_opt.xyz", atoms)

        vib_dir = OUT_DIR / f"_tmp_vib_xtb_{label}"
        if vib_dir.exists():
            shutil.rmtree(vib_dir)
        import sys
        sys.path.insert(0, str(BASE_DIR.parent))
        from hessian_eckart import analyze_hessian_eckart

        vib = Vibrations(atoms, name=str(vib_dir), delta=0.01)
        vib.run()
        H_cart = vib.get_vibrations().get_hessian_2d()
        vib.clean()
        if vib_dir.exists():
            shutil.rmtree(vib_dir)

        eck = analyze_hessian_eckart(atoms, H_cart)
        freqs = eck["internal_projected_frequencies_cm1"]
        n_imag = eck["n_imag_internal_genuine"]
        internal = [f * invcm for f in freqs if f > 0.0]
        zpe = 0.5 * float(np.sum(internal))

        thermo = IdealGasThermo(
            vib_energies=internal,
            potentialenergy=e_opt,
            atoms=atoms,
            geometry=geom,
            symmetrynumber=sym,
            spin=0,
        )
        h_298 = float(thermo.get_enthalpy(temperature=298.15, verbose=False))
        results[label] = {"atoms": atoms, "e_opt": e_opt, "zpe": zpe, "h_298": h_298}
        summary_species[label] = {
            "g2_name": g2_name,
            "formula": atoms.get_chemical_formula(),
            "n_atoms": len(atoms),
            "geometry": geom,
            "symmetry_number": sym,
            "bfgs_steps": opt.nsteps,
            "max_residual_force_eV_A": f_res,
            "E_elec_eV": e_opt,
            "ZPE_eV": zpe,
            "H_298K_eV": h_298,
            "H_thermal_eV": h_298 - (e_opt + zpe),
            "n_imaginary_modes": n_imag,
            "frequencies_cm1": [round(x, 2) for x in freqs],
        }
        print(f"[{label:<4}] steps={opt.nsteps:<2} | fmax={f_res:.2e} | E_opt={e_opt:11.6f} eV | ZPE={zpe:.4f} eV | n_imag={n_imag}")

    bonds = {
        "H-H_in_H2_A": round(float(results["H2"]["atoms"].get_distance(0, 1)), 4),
        "CC_in_C3H6_A": get_cc_bonds(results["C3H6"]["atoms"]),
        "CC_in_C3H8_A": get_cc_bonds(results["C3H8"]["atoms"]),
    }

    dE_elec = results["C3H8"]["e_opt"] - (results["C3H6"]["e_opt"] + results["H2"]["e_opt"])
    dZPE = results["C3H8"]["zpe"] - (results["C3H6"]["zpe"] + results["H2"]["zpe"])
    dE_0K = dE_elec + dZPE
    dH_298 = results["C3H8"]["h_298"] - (results["C3H6"]["h_298"] + results["H2"]["h_298"])
    dH_therm = dH_298 - dE_0K

    to_kj = lambda e: float(e / (kJ / mol))
    to_kcal = lambda e: float(e / (kcal / mol))
    dH_kj = to_kj(dH_298)
    abs_err = dH_kj - EXPT_DH_KJ
    rel_err = 100.0 * abs_err / abs(EXPT_DH_KJ)

    print("\n=== Propene Hydrogenation Summary (GFN2-xTB) ===")
    print(f"Electronic dE_rxn  : {dE_elec:8.4f} eV  ({to_kj(dE_elec):8.2f} kJ/mol)")
    print(f"Zero-Point dZPE    : {dZPE:+8.4f} eV  ({to_kj(dZPE):+8.2f} kJ/mol)")
    print(f"ZPE-Corr dE_0K     : {dE_0K:8.4f} eV  ({to_kj(dE_0K):8.2f} kJ/mol)")
    print(f"Thermal dH_therm   : {dH_therm:+8.4f} eV  ({to_kj(dH_therm):+8.2f} kJ/mol)")
    print(f"Enthalpy dH_298K   : {dH_298:8.4f} eV  ({dH_kj:8.2f} kJ/mol)  [Expt ref: {EXPT_DH_KJ:.2f} kJ/mol]")
    print(f"Error vs. NIST     : {abs_err:+8.2f} kJ/mol ({rel_err:+.2f}%)")

    payload = {
        "challenge": "Challenge_03",
        "method": "GFN2-xTB",
        "versions": {"ase": ase.__version__, "xtb_python": "22.1", "xtb": "6.7.1"},
        "reaction": "C3H6(g, propene) + H2(g) -> C3H8(g, propane)",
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
            "dH_298K_eV": dH_298,
            "dH_298K_kJ_mol": dH_kj,
            "dH_298K_kcal_mol": to_kcal(dH_298),
            "expt_ref_kJ_mol": EXPT_DH_KJ,
            "abs_error_kJ_mol": abs_err,
            "rel_error_pct": rel_err,
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_json = OUT_DIR / "propene_hydrogenation_xtb.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved structured results to: {out_json} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

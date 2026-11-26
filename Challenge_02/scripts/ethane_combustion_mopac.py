#!/usr/bin/env python3
"""
Challenge 02 — Gas-Phase Ethane Combustion Enthalpy via MOPAC (PM7)
===================================================================
Reaction: C2H6(g) + 7/2 O2(g) -> 2 CO2(g) + 3 H2O(g)
Official NIST reference (LHV, 298.15 K): -1428.70 kJ/mol (-14.807 eV, -341.47 kcal/mol)
MOPAC's FINAL HEAT OF FORMATION is already parameterized as dHf(298.15 K);
no ZPE or thermal correction is added to avoid double counting.
Both raw PM7 dHf(O2) and standard elemental reference dHf(O2) = 0.00 kJ/mol are reported.
Harmonic vibrations are also computed for completeness and stationary-point verification.
"""

import json
import os
import shutil
import time
from pathlib import Path

import numpy as np
import ase
from ase.build import molecule
from ase.io import write
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.units import kJ, mol, kcal, invcm
from ase.calculators.mopac import MOPAC

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_mopac"
GEOM_DIR.mkdir(parents=True, exist_ok=True)
SCRATCH_DIR = OUT_DIR / "_tmp_mopac_ch02"
SCRATCH_DIR.mkdir(parents=True, exist_ok=True)

METHOD = "PM7"
EXPT_DHF = {"C2H6": -83.80, "O2": 0.00, "CO2": -393.51, "H2O": -241.83}
EXPT_DC_H = -1428.70  # kJ/mol
NULL_DEV = "NUL" if os.name == "nt" else "/dev/null"


def make_mopac_calc(label: str, is_triplet: bool = False) -> MOPAC:
    spin_kw = " TRIPLET UHF" if is_triplet else ""
    return MOPAC(
        label=str(SCRATCH_DIR / label),
        method=METHOD,
        task=f"1SCF GRADIENTS PRECISE{spin_kw}",
        command=f"mopac PREFIX.mop > {NULL_DEV} 2>&1",
    )


def relax_and_get_dhf(name: str, is_triplet: bool = False, fmax: float = 5e-4):
    atoms = molecule(name)
    atoms.pbc = False
    calc = make_mopac_calc(f"mopac_opt_{name}", is_triplet=is_triplet)
    atoms.calc = calc
    opt = BFGS(atoms, logfile=None)
    opt.run(fmax=fmax)
    _ = atoms.get_potential_energy()
    dhf_ev = float(calc.get_final_heat_of_formation())
    f_res = float(np.abs(atoms.get_forces()).max())
    write(GEOM_DIR / f"{name}_mopac_pm7_opt.xyz", atoms)
    return atoms, dhf_ev, opt.nsteps, f_res


def analyze_vibrations(name: str, atoms, geometry: str, is_triplet: bool = False):
    import sys
    sys.path.insert(0, str(BASE_DIR.parent))
    from hessian_eckart import analyze_hessian_eckart

    vib_dir = SCRATCH_DIR / f"vib_{name}"
    if vib_dir.exists():
        shutil.rmtree(vib_dir)
    atoms.calc = make_mopac_calc(f"mopac_vib_{name}", is_triplet=is_triplet)
    vib = Vibrations(atoms, name=str(vib_dir), delta=0.01)
    vib.run()
    H_cart = vib.get_vibrations().get_hessian_2d()
    vib.clean()
    if vib_dir.exists():
        shutil.rmtree(vib_dir)

    eck = analyze_hessian_eckart(atoms, H_cart)
    freqs_cm1 = eck["internal_projected_frequencies_cm1"]
    n_imag = eck["n_imag_internal_genuine"]
    zpe = eck["zpe_projected_eV"]
    return freqs_cm1, zpe, n_imag


def main():
    t0 = time.perf_counter()
    specs = {
        "C2H6": ("nonlinear", False),
        "O2":   ("linear",    True),
        "CO2":  ("linear",    False),
        "H2O":  ("nonlinear", False),
    }

    print("=== Challenge 02: Ethane Combustion Enthalpy (MOPAC PM7) ===")
    print("Reaction           : C2H6(g) + 3.5 O2(g) -> 2 CO2(g) + 3 H2O(g)")
    print("Energy Definition  : FINAL HEAT OF FORMATION dHf(298.15 K) (no ZPE/thermal added)")

    to_kj = lambda e: float(e / (kJ / mol))
    results = {}
    summary_species = {}

    for name, (geom, is_triplet) in specs.items():
        atoms, dhf_ev, steps, f_res = relax_and_get_dhf(name, is_triplet=is_triplet, fmax=5e-4)
        freqs, zpe, n_imag = analyze_vibrations(name, atoms, geom, is_triplet=is_triplet)
        results[name] = {"atoms": atoms, "dhf_ev": dhf_ev, "dhf_kj": to_kj(dhf_ev)}
        summary_species[name] = {
            "formula": atoms.get_chemical_formula(),
            "n_atoms": len(atoms),
            "geometry": geom,
            "multiplicity": 3 if is_triplet else 1,
            "bfgs_steps": steps,
            "max_residual_force_eV_A": f_res,
            "dHf_298K_eV": dhf_ev,
            "dHf_298K_kJ_mol": to_kj(dhf_ev),
            "expt_dHf_kJ_mol": EXPT_DHF[name],
            "ZPE_info_only_eV": zpe,
            "n_imaginary_modes": n_imag,
            "frequencies_cm1": [round(x, 2) for x in freqs],
        }
        state = "triplet" if is_triplet else "singlet"
        print(
            f"[{name:<4} ({state:<7})] steps={steps:<2} | fmax={f_res:.2e} | "
            f"dHf_298K={to_kj(dhf_ev):+8.2f} kJ/mol (Expt: {EXPT_DHF[name]:+7.2f}) | n_imag={n_imag}"
        )

    d = {k: v["dhf_kj"] for k, v in results.items()}
    dc_raw_kj = (2.0 * d["CO2"] + 3.0 * d["H2O"]) - (d["C2H6"] + 3.5 * d["O2"])
    dc_ref_kj = (2.0 * d["CO2"] + 3.0 * d["H2O"]) - (d["C2H6"] + 3.5 * 0.0)

    bonds = {
        "C-C_in_C2H6_A": round(float(results["C2H6"]["atoms"].get_distance(0, 1)), 4),
        "C-H_in_C2H6_A": round(float(results["C2H6"]["atoms"].get_distance(0, 2)), 4),
        "O=O_in_O2_A":   round(float(results["O2"]["atoms"].get_distance(0, 1)), 4),
        "C=O_in_CO2_A":  round(float(results["CO2"]["atoms"].get_distance(0, 1)), 4),
        "O-H_in_H2O_A":  round(float(results["H2O"]["atoms"].get_distance(0, 1)), 4),
    }

    print("\n=== Gas-Phase Ethane Combustion Summary (MOPAC PM7) ===")
    print(f"dcH_298K (PM7 raw O2)     : {dc_raw_kj:+9.2f} kJ/mol  ({dc_raw_kj * (kJ / mol):+.4f} eV) | err={dc_raw_kj - EXPT_DC_H:+.2f} kJ/mol ({100*(dc_raw_kj - EXPT_DC_H)/abs(EXPT_DC_H):+.2f}%)")
    print(f"dcH_298K (dHf(O2)=0 ref)  : {dc_ref_kj:+9.2f} kJ/mol  ({dc_ref_kj * (kJ / mol):+.4f} eV) | err={dc_ref_kj - EXPT_DC_H:+.2f} kJ/mol ({100*(dc_ref_kj - EXPT_DC_H)/abs(EXPT_DC_H):+.2f}%)")
    print(f"NIST Expt LHV             : {EXPT_DC_H:+9.2f} kJ/mol")

    payload = {
        "challenge": "Challenge_02",
        "method": "MOPAC PM7",
        "versions": {"ase": ase.__version__, "mopac": "23.2.5"},
        "reaction": "C2H6(g) + 3.5 O2(g) -> 2 CO2(g) + 3 H2O(g)",
        "species": summary_species,
        "bond_lengths": bonds,
        "energetics": {
            "dcH_298K_raw_O2_kJ_mol": dc_raw_kj,
            "dcH_298K_raw_O2_eV": float(dc_raw_kj * (kJ / mol)),
            "dcH_298K_ref_O2_kJ_mol": dc_ref_kj,
            "dcH_298K_ref_O2_eV": float(dc_ref_kj * (kJ / mol)),
            "dcH_298K_ref_O2_kcal_mol": float(dc_ref_kj * (kJ / mol) / (kcal / mol)),
            "expt_ref_kJ_mol": EXPT_DC_H,
            "abs_error_raw_kJ_mol": dc_raw_kj - EXPT_DC_H,
            "rel_error_raw_pct": 100.0 * (dc_raw_kj - EXPT_DC_H) / abs(EXPT_DC_H),
            "abs_error_ref_kJ_mol": dc_ref_kj - EXPT_DC_H,
            "rel_error_ref_pct": 100.0 * (dc_ref_kj - EXPT_DC_H) / abs(EXPT_DC_H),
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }

    # Preserve final .mop/.out samples for C2H6 and O2, then clean scratch
    sample_dir = OUT_DIR / "mopac_raw_samples"
    sample_dir.mkdir(exist_ok=True)
    for sp in ("C2H6", "O2", "CO2", "H2O"):
        for ext in (".mop", ".out"):
            src = SCRATCH_DIR / f"mopac_opt_{sp}{ext}"
            if src.exists():
                shutil.copy2(src, sample_dir / src.name)
    shutil.rmtree(SCRATCH_DIR, ignore_errors=True)

    out_json = OUT_DIR / "ethane_combustion_mopac.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved structured results to: {out_json} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

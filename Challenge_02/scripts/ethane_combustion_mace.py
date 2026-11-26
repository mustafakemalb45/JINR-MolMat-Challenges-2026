#!/usr/bin/env python3
"""
Challenge 02 — Gas-Phase Ethane Combustion Enthalpy via MACE-MP-0 (+D3)
=======================================================================
Reaction: C2H6(g) + 7/2 O2(g) -> 2 CO2(g) + 3 H2O(g)
Official NIST reference (LHV, 298.15 K): -1428.70 kJ/mol (-14.807 eV, -341.47 kcal/mol)
Adapted from official exercise_02/mace-ase/methane_combustion_mace.py.
"""

import json
import os
import shutil
import time
from pathlib import Path

os.environ.setdefault("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD", "1")

import numpy as np
import torch
import ase
import mace
from ase.build import molecule
from ase.io import write
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.thermochemistry import IdealGasThermo
from ase.units import kJ, mol, kcal, invcm
from mace.calculators import mace_mp

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_mace"
GEOM_DIR.mkdir(parents=True, exist_ok=True)

EXPT_DC_H_KJ = -1428.70  # NIST LHV at 298.15 K


def relax_molecule(name, calc, fmax=5e-4):
    atoms = molecule(name)
    atoms.center(vacuum=12.0)
    atoms.calc = calc
    opt = BFGS(atoms, logfile=None)
    opt.run(fmax=fmax)
    e_opt = float(atoms.get_potential_energy())
    f_res = float(np.abs(atoms.get_forces()).max())
    write(GEOM_DIR / f"{name}_mace_opt.xyz", atoms)
    return atoms, e_opt, opt.nsteps, f_res


def analyze_vibrations(name, atoms, e_pot, geometry, symmetrynumber, spin=0):
    import sys
    sys.path.insert(0, str(BASE_DIR.parent))
    from hessian_eckart import analyze_hessian_eckart

    vib_dir = OUT_DIR / f"_tmp_vib_mace_{name}"
    if vib_dir.exists():
        shutil.rmtree(vib_dir)

    vib = Vibrations(atoms, name=str(vib_dir), delta=0.01)
    vib.run()
    H_cart = vib.get_vibrations().get_hessian_2d()
    vib.clean()
    if vib_dir.exists():
        shutil.rmtree(vib_dir)

    eck = analyze_hessian_eckart(atoms, H_cart)
    internal_cm1 = eck["internal_projected_frequencies_cm1"]
    n_imag = eck["n_imag_internal_genuine"]
    internal_energies = [f * invcm for f in internal_cm1 if f > 0.0]
    zpe = 0.5 * float(np.sum(internal_energies))

    thermo = IdealGasThermo(
        vib_energies=internal_energies,
        potentialenergy=e_pot,
        atoms=atoms,
        geometry=geometry,
        symmetrynumber=symmetrynumber,
        spin=spin,
    )
    h_298 = float(thermo.get_enthalpy(temperature=298.15, verbose=False))
    return internal_cm1, zpe, h_298, n_imag


def main():
    t0 = time.perf_counter()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    model_variant = "medium"

    print("=== Challenge 02: Ethane Combustion Enthalpy (MACE-MP-0 + D3) ===")
    print(f"Model Variant      : MACE-MP-0 ({model_variant}) + D3 dispersion")
    print(f"Compute Device     : {device} (PyTorch {torch.__version__}, MACE {mace.__version__}, ASE {ase.__version__})")
    print("Reaction           : C2H6(g) + 3.5 O2(g) -> 2 CO2(g) + 3 H2O(g)")
    print("Spin Treatment     : Spin-polarized PBE reference (S=1 for triplet O2 in IdealGasThermo)")

    calc = mace_mp(
        model=model_variant,
        dispersion=True,
        default_dtype="float64",
        device=device,
    )

    specs = {
        "C2H6": ("nonlinear", 6, 0),
        "O2":   ("linear",    2, 1),
        "CO2":  ("linear",    2, 0),
        "H2O":  ("nonlinear", 2, 0),
    }

    print("\n=== Tight Geometry Optimization & Harmonic Vibrations (fmax=5e-4 eV/A, delta=0.01 A) ===")
    results = {}
    summary_species = {}
    for name, (geom, sym, spin) in specs.items():
        atoms, e_opt, steps, f_res = relax_molecule(name, calc, fmax=5e-4)
        freqs_cm1, zpe, h_298, n_imag = analyze_vibrations(name, atoms, e_opt, geom, sym, spin=spin)
        results[name] = {"atoms": atoms, "e_opt": e_opt, "zpe": zpe, "h_298": h_298, "freqs": freqs_cm1}
        summary_species[name] = {
            "formula": atoms.get_chemical_formula(),
            "n_atoms": len(atoms),
            "geometry": geom,
            "symmetry_number": sym,
            "spin_S": spin,
            "multiplicity": 2 * spin + 1,
            "bfgs_steps": steps,
            "max_residual_force_eV_A": f_res,
            "E_elec_eV": e_opt,
            "ZPE_eV": zpe,
            "H_298K_eV": h_298,
            "H_thermal_eV": h_298 - (e_opt + zpe),
            "n_internal_modes": len(freqs_cm1),
            "n_imaginary_modes": n_imag,
            "frequencies_cm1": [round(x, 2) for x in freqs_cm1],
        }
        state_label = "triplet" if spin == 1 else "singlet"
        print(
            f"\n[{name:<4} ({state_label})] steps={steps:<2} | fmax={f_res:.2e} eV/A | "
            f"E_opt={e_opt:11.6f} eV | ZPE={zpe:.4f} eV | n_imag={n_imag}"
        )
        print("  Internal frequencies (cm^-1):", ", ".join(f"{f:.1f}" for f in freqs_cm1))

    # Relaxed bond lengths
    d_cc = float(results["C2H6"]["atoms"].get_distance(0, 1))
    d_ch = float(results["C2H6"]["atoms"].get_distance(0, 2))
    d_oo = float(results["O2"]["atoms"].get_distance(0, 1))
    d_co = float(results["CO2"]["atoms"].get_distance(0, 1))
    d_oh = float(results["H2O"]["atoms"].get_distance(0, 1))

    bonds = {
        "C-C_in_C2H6_A": round(d_cc, 4),
        "C-H_in_C2H6_A": round(d_ch, 4),
        "O=O_in_O2_A": round(d_oo, 4),
        "C=O_in_CO2_A": round(d_co, 4),
        "O-H_in_H2O_A": round(d_oh, 4),
    }

    print("\n=== Relaxed Bond Lengths vs. Experiment ===")
    print(f"C-C in C2H6        : {d_cc:.4f} A  (Expt: 1.535 A)")
    print(f"C-H in C2H6        : {d_ch:.4f} A  (Expt: 1.094 A)")
    print(f"O=O in O2 (triplet): {d_oo:.4f} A  (Expt: 1.208 A)")
    print(f"C=O in CO2         : {d_co:.4f} A  (Expt: 1.160 A)")
    print(f"O-H in H2O         : {d_oh:.4f} A  (Expt: 0.958 A)")

    # Stoichiometry check: C2H6 + 3.5 O2 -> 2 CO2 + 3 H2O
    dE_elec = (2.0 * results["CO2"]["e_opt"] + 3.0 * results["H2O"]["e_opt"]) - (
        results["C2H6"]["e_opt"] + 3.5 * results["O2"]["e_opt"]
    )
    dZPE = (2.0 * results["CO2"]["zpe"] + 3.0 * results["H2O"]["zpe"]) - (
        results["C2H6"]["zpe"] + 3.5 * results["O2"]["zpe"]
    )
    dE_0K = dE_elec + dZPE
    dH_298 = (2.0 * results["CO2"]["h_298"] + 3.0 * results["H2O"]["h_298"]) - (
        results["C2H6"]["h_298"] + 3.5 * results["O2"]["h_298"]
    )
    dH_therm = dH_298 - dE_0K

    to_kj = lambda e: float(e / (kJ / mol))
    to_kcal = lambda e: float(e / (kcal / mol))

    dH_kj = to_kj(dH_298)
    abs_err_kj = dH_kj - EXPT_DC_H_KJ
    rel_err_pct = 100.0 * abs_err_kj / abs(EXPT_DC_H_KJ)

    print("\n=== Gas-Phase Ethane Combustion Summary (MACE-MP-0 + D3) ===")
    print(f"Electronic dE_rxn  : {dE_elec:9.4f} eV  ({to_kj(dE_elec):9.2f} kJ/mol)")
    print(f"Zero-Point dZPE    : {dZPE:+9.4f} eV  ({to_kj(dZPE):+9.2f} kJ/mol)")
    print(f"ZPE-Corr dE_0K     : {dE_0K:9.4f} eV  ({to_kj(dE_0K):9.2f} kJ/mol)")
    print(f"Thermal dH_therm   : {dH_therm:+9.4f} eV  ({to_kj(dH_therm):+9.2f} kJ/mol)")
    print(f"Enthalpy dcH_298K  : {dH_298:9.4f} eV  ({dH_kj:9.2f} kJ/mol | {to_kcal(dH_298):8.2f} kcal/mol)")
    print(f"NIST Expt LHV      : {EXPT_DC_H_KJ * (kJ / mol):9.4f} eV  ({EXPT_DC_H_KJ:9.2f} kJ/mol)")
    print(f"Error vs. NIST     : {abs_err_kj:+9.2f} kJ/mol ({rel_err_pct:+.2f}%)")

    payload = {
        "challenge": "Challenge_02",
        "method": f"MACE-MP-0 ({model_variant}) + D3",
        "device": device,
        "versions": {"ase": ase.__version__, "mace": mace.__version__, "torch": torch.__version__},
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
            "expt_ref_kJ_mol": EXPT_DC_H_KJ,
            "abs_error_kJ_mol": abs_err_kj,
            "rel_error_pct": rel_err_pct,
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_json = OUT_DIR / "ethane_combustion_mace.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved structured results to: {out_json} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

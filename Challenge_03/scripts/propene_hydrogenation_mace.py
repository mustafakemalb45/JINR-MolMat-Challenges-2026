#!/usr/bin/env python3
"""
Challenge 03 — Gas-Phase Propene Hydrogenation Enthalpy via MACE-OFF23 (medium)
===============================================================================
Reaction: C3H6(g, propene) + H2(g) -> C3H8(g, propane)
Official NIST reference (298.15 K): -125.11 kJ/mol (-1.2967 eV, -29.90 kcal/mol)
Adapted from official exercise_03/mace-mlip-ase/ethene_hydrogenation_mace.py.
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
from mace.calculators import mace_off

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_mace"
GEOM_DIR.mkdir(parents=True, exist_ok=True)

EXPT_DH_KJ = -125.11  # NIST: -104.7 - (+20.41 + 0.00) = -125.11 kJ/mol


def relax_molecule(label, g2_name, calc, fmax=5e-4):
    atoms = molecule(g2_name)
    atoms.center(vacuum=12.0)
    atoms.calc = calc
    opt = BFGS(atoms, logfile=None)
    opt.run(fmax=fmax)
    e_opt = float(atoms.get_potential_energy())
    f_res = float(np.abs(atoms.get_forces()).max())
    write(GEOM_DIR / f"{label}_mace_opt.xyz", atoms)
    return atoms, e_opt, opt.nsteps, f_res


def analyze_vibrations(label, atoms, e_pot, geometry, symmetrynumber):
    import sys
    sys.path.insert(0, str(BASE_DIR.parent))
    from hessian_eckart import analyze_hessian_eckart

    vib_dir = OUT_DIR / f"_tmp_vib_mace_{label}"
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
        spin=0,
    )
    h_298 = float(thermo.get_enthalpy(temperature=298.15, verbose=False))
    return internal_cm1, zpe, h_298, n_imag


def get_cc_bonds(atoms):
    """Return sorted C-C distances (< 1.8 A) to unambiguously identify C=C vs C-C."""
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
    device = "cuda" if torch.cuda.is_available() else "cpu"
    model_size = "medium"

    print("=== Challenge 03: Propene Hydrogenation Enthalpy (MACE-OFF23) ===")
    print(f"Model Variant      : MACE-OFF23 ({model_size})")
    print(f"Compute Device     : {device} (PyTorch {torch.__version__}, MACE {mace.__version__}, ASE {ase.__version__})")
    print("Reference Level    : wB97M-D3(BJ)/def2-TZVPPD")
    print("Reaction           : C3H6(g, propene) + H2(g) -> C3H8(g, propane)")

    calc = mace_off(model=model_size, device=device, default_dtype="float64")

    # Note: G2 'C3H6_Cs' is propene (Cs symmetry, sigma=1); 'C3H6_D3h' is cyclopropane!
    specs = {
        "H2":   ("H2",      "linear",    2),
        "C3H6": ("C3H6_Cs", "nonlinear", 1),
        "C3H8": ("C3H8",    "nonlinear", 2),
    }

    print("\n=== Tight Geometry Optimization & Harmonic Vibrations (fmax=5e-4 eV/A, delta=0.01 A) ===")
    results = {}
    summary_species = {}
    for label, (g2_name, geom, sym) in specs.items():
        atoms, e_opt, steps, f_res = relax_molecule(label, g2_name, calc, fmax=5e-4)
        freqs_cm1, zpe, h_298, n_imag = analyze_vibrations(label, atoms, e_opt, geom, sym)
        results[label] = {"atoms": atoms, "e_opt": e_opt, "zpe": zpe, "h_298": h_298, "freqs": freqs_cm1}
        summary_species[label] = {
            "g2_name": g2_name,
            "formula": atoms.get_chemical_formula(),
            "n_atoms": len(atoms),
            "geometry": geom,
            "symmetry_number": sym,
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
        print(
            f"\n[{label:<4} ({g2_name:<7})] steps={steps:<2} | fmax={f_res:.2e} eV/A | "
            f"E_opt={e_opt:12.6f} eV | ZPE={zpe:.4f} eV | n_imag={n_imag}"
        )
        print("  Internal frequencies (cm^-1):", ", ".join(f"{f:.1f}" for f in freqs_cm1))

    d_hh = float(results["H2"]["atoms"].get_distance(0, 1))
    cc_propene = get_cc_bonds(results["C3H6"]["atoms"])
    cc_propane = get_cc_bonds(results["C3H8"]["atoms"])
    assert len(cc_propene) == 2 and cc_propene[0] < 1.38 and cc_propene[1] > 1.45, f"Unexpected propene C-C: {cc_propene}"
    assert len(cc_propane) == 2 and all(d > 1.48 for d in cc_propane), f"Unexpected propane C-C: {cc_propane}"

    print("\n=== Relaxed Bond Lengths vs. Experiment ===")
    print(f"H-H in H2          : {d_hh:.4f} A  (Expt: 0.741 A)")
    print(f"C=C, C-C in C3H6   : {cc_propene[0]:.4f} A, {cc_propene[1]:.4f} A  (Expt: 1.336 A, 1.501 A)")
    print(f"C-C in C3H8        : {cc_propane[0]:.4f} A, {cc_propane[1]:.4f} A  (Expt: 1.532 A)")

    dE_elec = results["C3H8"]["e_opt"] - (results["C3H6"]["e_opt"] + results["H2"]["e_opt"])
    dZPE = results["C3H8"]["zpe"] - (results["C3H6"]["zpe"] + results["H2"]["zpe"])
    dE_0K = dE_elec + dZPE
    dH_298 = results["C3H8"]["h_298"] - (results["C3H6"]["h_298"] + results["H2"]["h_298"])
    dH_therm = dH_298 - dE_0K

    to_kj = lambda e: float(e / (kJ / mol))
    to_kcal = lambda e: float(e / (kcal / mol))
    dH_kj = to_kj(dH_298)
    abs_err_kj = dH_kj - EXPT_DH_KJ
    rel_err_pct = 100.0 * abs_err_kj / abs(EXPT_DH_KJ)

    print("\n=== Propene Hydrogenation Summary (MACE-OFF23 medium): C3H6 + H2 -> C3H8 ===")
    print(f"Electronic dE_rxn  : {dE_elec:8.4f} eV  ({to_kj(dE_elec):8.2f} kJ/mol)")
    print(f"Zero-Point dZPE    : {dZPE:+8.4f} eV  ({to_kj(dZPE):+8.2f} kJ/mol)")
    print(f"ZPE-Corr dE_0K     : {dE_0K:8.4f} eV  ({to_kj(dE_0K):8.2f} kJ/mol)")
    print(f"Thermal dH_therm   : {dH_therm:+8.4f} eV  ({to_kj(dH_therm):+8.2f} kJ/mol)")
    print(f"Enthalpy dH_298K   : {dH_298:8.4f} eV  ({dH_kj:8.2f} kJ/mol | {to_kcal(dH_298):7.2f} kcal/mol)")
    print(f"NIST Expt Ref      : {EXPT_DH_KJ * (kJ / mol):8.4f} eV  ({EXPT_DH_KJ:8.2f} kJ/mol)")
    print(f"Error vs. NIST     : {abs_err_kj:+8.2f} kJ/mol ({rel_err_pct:+.2f}%)")

    payload = {
        "challenge": "Challenge_03",
        "method": f"MACE-OFF23 ({model_size})",
        "device": device,
        "versions": {"ase": ase.__version__, "mace": mace.__version__, "torch": torch.__version__},
        "reaction": "C3H6(g, propene) + H2(g) -> C3H8(g, propane)",
        "species": summary_species,
        "bond_lengths": {
            "H-H_in_H2_A": round(d_hh, 4),
            "CC_in_C3H6_A": cc_propene,
            "CC_in_C3H8_A": cc_propane,
        },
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
            "abs_error_kJ_mol": abs_err_kj,
            "rel_error_pct": rel_err_pct,
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_json = OUT_DIR / "propene_hydrogenation_mace.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved structured results to: {out_json} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

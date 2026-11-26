#!/usr/bin/env python3
"""
Challenge 04a — Diels-Alder Cycloaddition via GFN2-xTB
======================================================
Reaction: 1,3-butadiene (C4H6) + acrylonitrile (C3H3N) -> 4-cyanocyclohexene (C7H9N)
Official NIST/Pedley reference (298.15 K): -170.10 kJ/mol (-1.7630 eV, -40.65 kcal/mol)
"""

import json
import shutil
import time
from pathlib import Path

import numpy as np
import ase
from ase import Atoms
from ase.build import molecule
from ase.io import write
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.thermochemistry import IdealGasThermo
from ase.units import kJ, mol, kcal, invcm, kB
from xtb.ase.calculator import XTB

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_xtb"
GEOM_DIR.mkdir(parents=True, exist_ok=True)

EXPT_DRH_KJ = -170.10


def build_4_cyanocyclohexene(conformer="eq"):
    symbols = ["C"] * 6 + ["H"] * 10
    positions = np.array([
        [ 0.000,  0.668,  1.258],
        [ 0.000, -0.668,  1.258],
        [-0.145, -1.495, -0.002],
        [ 0.258, -0.748, -1.275],
        [-0.258,  0.748, -1.275],
        [ 0.145,  1.495, -0.002],
        [ 0.032,  1.225,  2.193],
        [ 0.032, -1.225,  2.193],
        [ 0.453, -2.411,  0.088],
        [-1.193, -1.825, -0.082],
        [ 1.351, -0.822, -1.352],
        [-0.145, -1.262, -2.155],
        [-1.351,  0.822, -1.352],
        [ 0.145,  1.262, -2.155],
        [ 1.193,  1.825, -0.082],
        [-0.453,  2.411,  0.088],
    ], dtype=float)
    replace_idx = 11 if conformer == "eq" else 10
    c4_pos = positions[3]
    u = positions[replace_idx] - c4_pos
    u = u / np.linalg.norm(u)
    c_cn_pos = c4_pos + 1.47 * u
    n_cn_pos = c_cn_pos + 1.16 * u
    new_syms = [s for i, s in enumerate(symbols) if i != replace_idx] + ["C", "N"]
    new_pos = [positions[i] for i in range(len(symbols)) if i != replace_idx] + [c_cn_pos, n_cn_pos]
    return Atoms(symbols=new_syms, positions=new_pos)


def build_species(label):
    if label == "C4H6":
        return molecule("butadiene")
    if label == "C3H3N":
        return molecule("H2CCHCN")
    if label == "C7H9N_eq":
        return build_4_cyanocyclohexene("eq")
    if label == "C7H9N_ax":
        return build_4_cyanocyclohexene("ax")
    raise ValueError(label)


def main():
    t0 = time.perf_counter()
    print("=== Challenge 04a: Diels-Alder Cycloaddition (GFN2-xTB) ===")
    print("Reaction           : C4H6(1,3-butadiene) + C3H3N(acrylonitrile) -> C7H9N(4-cyanocyclohexene)")

    species_list = [
        ("C4H6",     "1,3-butadiene",       2),
        ("C3H3N",    "acrylonitrile",       1),
        ("C7H9N_eq", "4-CN-cyclohexene eq", 1),
        ("C7H9N_ax", "4-CN-cyclohexene ax", 1),
    ]

    results = {}
    for label, disp, sym in species_list:
        atoms = build_species(label)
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
            geometry="nonlinear",
            symmetrynumber=sym,
            spin=0,
        )
        h_298 = float(thermo.get_enthalpy(temperature=298.15, verbose=False))
        g_298 = float(thermo.get_gibbs_energy(temperature=298.15, pressure=101325.0, verbose=False))

        results[label] = {
            "formula": atoms.get_chemical_formula(),
            "n_atoms": len(atoms),
            "symmetry_number": sym,
            "bfgs_steps": opt.nsteps,
            "max_residual_force_eV_A": f_res,
            "E_elec_eV": e_opt,
            "ZPE_eV": zpe,
            "H_298K_eV": h_298,
            "G_298K_eV": g_298,
            "H_thermal_eV": h_298 - (e_opt + zpe),
            "n_imaginary_modes": n_imag,
            "lowest_5_freqs_cm1": [round(x, 2) for x in freqs[:5]],
        }
        print(f"[{label:<8} ({disp:<19})] steps={opt.nsteps:<3} | fmax={f_res:.2e} | E_opt={e_opt:11.6f} eV | ZPE={zpe:.4f} eV | n_imag={n_imag}")

    to_kj = lambda e: float(e / (kJ / mol))
    to_kcal = lambda e: float(e / (kcal / mol))

    dG_ax_eq = results["C7H9N_ax"]["G_298K_eV"] - results["C7H9N_eq"]["G_298K_eV"]
    w_ax = float(np.exp(-dG_ax_eq / (kB * 298.15)))
    p_eq, p_ax = 1.0 / (1.0 + w_ax), w_ax / (1.0 + w_ax)
    best_key = "C7H9N_eq" if results["C7H9N_eq"]["H_298K_eV"] <= results["C7H9N_ax"]["H_298K_eV"] else "C7H9N_ax"
    h_prod_boltz = p_eq * results["C7H9N_eq"]["H_298K_eV"] + p_ax * results["C7H9N_ax"]["H_298K_eV"]

    r = results
    dE_elec = r[best_key]["E_elec_eV"] - (r["C4H6"]["E_elec_eV"] + r["C3H3N"]["E_elec_eV"])
    dZPE = r[best_key]["ZPE_eV"] - (r["C4H6"]["ZPE_eV"] + r["C3H3N"]["ZPE_eV"])
    dE_0K = dE_elec + dZPE
    dH_298 = r[best_key]["H_298K_eV"] - (r["C4H6"]["H_298K_eV"] + r["C3H3N"]["H_298K_eV"])
    dH_therm = dH_298 - dE_0K
    dH_boltz = h_prod_boltz - (r["C4H6"]["H_298K_eV"] + r["C3H3N"]["H_298K_eV"])

    dH_kj = to_kj(dH_298)
    abs_err = dH_kj - EXPT_DRH_KJ
    rel_err = 100.0 * abs_err / abs(EXPT_DRH_KJ)

    print(f"\ndH(ax - eq) = {to_kj(r['C7H9N_ax']['H_298K_eV'] - r['C7H9N_eq']['H_298K_eV']):+.2f} kJ/mol | Primary: {best_key}")
    print(f"Electronic dE_rxn  : {dE_elec:8.4f} eV  ({to_kj(dE_elec):8.2f} kJ/mol)")
    print(f"Zero-Point dZPE    : {dZPE:+8.4f} eV  ({to_kj(dZPE):+8.2f} kJ/mol)")
    print(f"Thermal dH_therm   : {dH_therm:+8.4f} eV  ({to_kj(dH_therm):+8.2f} kJ/mol)")
    print(f"Reaction drH_298K  : {dH_298:8.4f} eV  ({dH_kj:8.2f} kJ/mol) [Boltz: {to_kj(dH_boltz):.2f} | Ref: {EXPT_DRH_KJ:.2f} kJ/mol]")
    print(f"Error vs. Ref      : {abs_err:+8.2f} kJ/mol ({rel_err:+.2f}%)")

    payload = {
        "challenge": "Challenge_04a",
        "method": "GFN2-xTB",
        "versions": {"ase": ase.__version__, "xtb_python": "22.1", "xtb": "6.7.1"},
        "reaction": "C4H6(g, 1,3-butadiene) + C3H3N(g, acrylonitrile) -> C7H9N(g, 4-cyanocyclohexene)",
        "primary_product_conformer": best_key,
        "conformer_analysis": {
            "dE_ax_minus_eq_kJ_mol": to_kj(r["C7H9N_ax"]["E_elec_eV"] - r["C7H9N_eq"]["E_elec_eV"]),
            "dH_ax_minus_eq_kJ_mol": to_kj(r["C7H9N_ax"]["H_298K_eV"] - r["C7H9N_eq"]["H_298K_eV"]),
            "dG_ax_minus_eq_kJ_mol": to_kj(dG_ax_eq),
            "boltzmann_pop_eq": p_eq,
            "boltzmann_pop_ax": p_ax,
        },
        "species": results,
        "energetics": {
            "dE_elec_eV": dE_elec,
            "dE_elec_kJ_mol": to_kj(dE_elec),
            "dZPE_eV": dZPE,
            "dZPE_kJ_mol": to_kj(dZPE),
            "dE_0K_eV": dE_0K,
            "dE_0K_kJ_mol": to_kj(dE_0K),
            "dH_therm_eV": dH_therm,
            "dH_therm_kJ_mol": to_kj(dH_therm),
            "drH_298K_eV": dH_298,
            "drH_298K_kJ_mol": dH_kj,
            "drH_298K_kcal_mol": to_kcal(dH_298),
            "drH_298K_boltz_kJ_mol": to_kj(dH_boltz),
            "expt_ref_kJ_mol": EXPT_DRH_KJ,
            "abs_error_kJ_mol": abs_err,
            "rel_error_pct": rel_err,
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_json = OUT_DIR / "diels_alder_acrylonitrile_xtb.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved structured results to: {out_json} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

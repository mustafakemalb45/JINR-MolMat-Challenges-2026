#!/usr/bin/env python3
"""
Challenge 04a — Gas-Phase Diels-Alder Cycloaddition via MACE-OFF23 (medium)
===========================================================================
Reaction: 1,3-butadiene (C4H6) + acrylonitrile (C3H3N) -> 4-cyanocyclohexene (C7H9N)
Official NIST/Pedley reference (298.15 K): -170.10 kJ/mol (-1.7630 eV, -40.65 kcal/mol)
Evaluates BOTH equatorial and axial conformers of 4-cyanocyclohexene and reports
the lower-energy half-chair conformer (equatorial) as well as the Boltzmann-weighted conformer average.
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
from ase import Atoms
from ase.build import molecule
from ase.io import write
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.thermochemistry import IdealGasThermo
from ase.units import kJ, mol, kcal, invcm, kB
from mace.calculators import mace_off

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_mace"
GEOM_DIR.mkdir(parents=True, exist_ok=True)

EXPT_DRH_KJ = -170.10  # NIST/Pedley: +120.5 - (+110.0 + 180.6) = -170.1 kJ/mol


def build_4_cyanocyclohexene(conformer="eq"):
    """
    Build 4-cyanocyclohexene (C7H9N) from half-chair cyclohexene (C6H10) by
    substituting one hydrogen on C4 (index 3) with a linear -C#N group
    (r(C-CN) = 1.47 A, r(C#N) = 1.16 A).

    In the half-chair coordinates below:
      C1=C2 are indices 0,1 (double bond)
      C3 is index 2, C4 is index 3, C5 is index 4, C6 is index 5
      H atoms on C4 (index 3, pos=[0.258, -0.748, -1.275]):
        index 10: [ 1.351, -0.822, -1.352]  -> axial (out-of-ring x direction)
        index 11: [-0.145, -1.262, -2.155]  -> equatorial (radial outward in yz plane)
    """
    symbols = ["C"] * 6 + ["H"] * 10
    positions = np.array([
        [ 0.000,  0.668,  1.258],   # 0: C1 (=C2)
        [ 0.000, -0.668,  1.258],   # 1: C2 (=C1)
        [-0.145, -1.495, -0.002],   # 2: C3
        [ 0.258, -0.748, -1.275],   # 3: C4 (substitution site)
        [-0.258,  0.748, -1.275],   # 4: C5
        [ 0.145,  1.495, -0.002],   # 5: C6
        [ 0.032,  1.225,  2.193],   # 6: H on C1
        [ 0.032, -1.225,  2.193],   # 7: H on C2
        [ 0.453, -2.411,  0.088],   # 8: H on C3
        [-1.193, -1.825, -0.082],   # 9: H on C3
        [ 1.351, -0.822, -1.352],   # 10: H_ax on C4
        [-0.145, -1.262, -2.155],   # 11: H_eq on C4
        [-1.351,  0.822, -1.352],   # 12: H_ax on C5
        [ 0.145,  1.262, -2.155],   # 13: H_eq on C5
        [ 1.193,  1.825, -0.082],   # 14: H on C6
        [-0.453,  2.411,  0.088],   # 15: H on C6
    ], dtype=float)

    replace_idx = 11 if conformer == "eq" else 10
    c4_pos = positions[3]
    h_pos = positions[replace_idx]
    u = h_pos - c4_pos
    u = u / np.linalg.norm(u)

    c_cn_pos = c4_pos + 1.47 * u
    n_cn_pos = c_cn_pos + 1.16 * u

    new_syms = [s for i, s in enumerate(symbols) if i != replace_idx] + ["C", "N"]
    new_pos = [positions[i] for i in range(len(symbols)) if i != replace_idx] + [c_cn_pos, n_cn_pos]
    atoms = Atoms(symbols=new_syms, positions=new_pos)
    assert atoms.get_chemical_formula() == "C7H9N", f"Formula mismatch: {atoms.get_chemical_formula()}"
    return atoms


def build_species(label):
    if label == "C4H6":
        return molecule("butadiene")
    if label == "C3H3N":
        return molecule("H2CCHCN")
    if label == "C7H9N_eq":
        return build_4_cyanocyclohexene("eq")
    if label == "C7H9N_ax":
        return build_4_cyanocyclohexene("ax")
    raise ValueError(f"Unknown species: {label}")


def relax_and_analyze(label, display_name, symmetrynumber, calc, fmax=5e-4):
    atoms = build_species(label)
    atoms.center(vacuum=12.0)
    atoms.calc = calc

    traj_file = GEOM_DIR / f"{label}_mace_opt.traj"
    opt = BFGS(atoms, logfile=None, trajectory=str(traj_file))
    opt.run(fmax=fmax)
    e_opt = float(atoms.get_potential_energy())
    f_res = float(np.abs(atoms.get_forces()).max())
    write(GEOM_DIR / f"{label}_mace_opt.xyz", atoms)

    vib_dir = OUT_DIR / f"_tmp_vib_mace_{label}"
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
    freqs_cm1 = eck["internal_projected_frequencies_cm1"]
    n_imag = eck["n_imag_internal_genuine"]
    internal = [f * invcm for f in freqs_cm1 if f > 0.0]
    zpe = 0.5 * float(np.sum(internal))

    thermo = IdealGasThermo(
        vib_energies=internal,
        potentialenergy=e_opt,
        atoms=atoms,
        geometry="nonlinear",
        symmetrynumber=symmetrynumber,
        spin=0,
    )
    h_298 = float(thermo.get_enthalpy(temperature=298.15, verbose=False))
    g_298 = float(thermo.get_gibbs_energy(temperature=298.15, pressure=101325.0, verbose=False))

    print(
        f"[{label:<8} ({display_name:<22})] steps={opt.nsteps:<3} | fmax={f_res:.2e} | "
        f"E_opt={e_opt:13.6f} eV | ZPE={zpe:.4f} eV | n_imag={n_imag}"
    )
    return {
        "atoms": atoms,
        "formula": atoms.get_chemical_formula(),
        "n_atoms": len(atoms),
        "symmetry_number": symmetrynumber,
        "bfgs_steps": opt.nsteps,
        "max_residual_force_eV_A": f_res,
        "E_elec_eV": e_opt,
        "ZPE_eV": zpe,
        "H_298K_eV": h_298,
        "G_298K_eV": g_298,
        "H_thermal_eV": h_298 - (e_opt + zpe),
        "n_internal_modes": len(freqs_cm1),
        "n_imaginary_modes": n_imag,
        "lowest_5_freqs_cm1": [round(x, 2) for x in freqs_cm1[:5]],
        "frequencies_cm1": [round(x, 2) for x in freqs_cm1],
    }


def main():
    t0 = time.perf_counter()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    model_variant = "medium"

    print("=== Challenge 04a: Diels-Alder Cycloaddition (MACE-OFF23) ===")
    print(f"Model Variant      : MACE-OFF23 ({model_variant})")
    print(f"Compute Device     : {device} (PyTorch {torch.__version__}, MACE {mace.__version__})")
    print("Reaction           : C4H6(1,3-butadiene) + C3H3N(acrylonitrile) -> C7H9N(4-cyanocyclohexene)")

    calc = mace_off(model=model_variant, device=device, default_dtype="float64")

    species_list = [
        ("C4H6",     "1,3-butadiene (C2h)",  2),
        ("C3H3N",    "acrylonitrile (Cs)",   1),
        ("C7H9N_eq", "4-CN-cyclohexene eq",  1),
        ("C7H9N_ax", "4-CN-cyclohexene ax",  1),
    ]

    results = {}
    for label, disp, sym in species_list:
        results[label] = relax_and_analyze(label, disp, sym, calc, fmax=5e-4)

    to_kj = lambda e: float(e / (kJ / mol))
    to_kcal = lambda e: float(e / (kcal / mol))

    # Conformer energy difference (A-value check: axial - equatorial)
    dE_ax_eq_kj = to_kj(results["C7H9N_ax"]["E_elec_eV"] - results["C7H9N_eq"]["E_elec_eV"])
    dH_ax_eq_kj = to_kj(results["C7H9N_ax"]["H_298K_eV"] - results["C7H9N_eq"]["H_298K_eV"])
    dG_ax_eq_eV = results["C7H9N_ax"]["G_298K_eV"] - results["C7H9N_eq"]["G_298K_eV"]
    w_ax = float(np.exp(-dG_ax_eq_eV / (kB * 298.15)))
    p_eq = 1.0 / (1.0 + w_ax)
    p_ax = w_ax / (1.0 + w_ax)

    # Pick lowest-H conformer as primary product + compute Boltzmann-weighted H
    best_key = "C7H9N_eq" if results["C7H9N_eq"]["H_298K_eV"] <= results["C7H9N_ax"]["H_298K_eV"] else "C7H9N_ax"
    h_prod_boltz = p_eq * results["C7H9N_eq"]["H_298K_eV"] + p_ax * results["C7H9N_ax"]["H_298K_eV"]

    r = results
    dE_elec = r[best_key]["E_elec_eV"] - (r["C4H6"]["E_elec_eV"] + r["C3H3N"]["E_elec_eV"])
    dZPE = r[best_key]["ZPE_eV"] - (r["C4H6"]["ZPE_eV"] + r["C3H3N"]["ZPE_eV"])
    dE_0K = dE_elec + dZPE
    dH_298 = r[best_key]["H_298K_eV"] - (r["C4H6"]["H_298K_eV"] + r["C3H3N"]["H_298K_eV"])
    dH_therm = dH_298 - dE_0K
    dH_298_boltz = h_prod_boltz - (r["C4H6"]["H_298K_eV"] + r["C3H3N"]["H_298K_eV"])

    dH_kj = to_kj(dH_298)
    abs_err_kj = dH_kj - EXPT_DRH_KJ
    rel_err_pct = 100.0 * abs_err_kj / abs(EXPT_DRH_KJ)

    # Key bond lengths
    def find_bond(atoms, s1, s2, dmax):
        syms = atoms.get_chemical_symbols()
        vals = []
        for i in range(len(atoms)):
            for j in range(i + 1, len(atoms)):
                if {syms[i], syms[j]} == {s1, s2}:
                    d = float(atoms.get_distance(i, j))
                    if d < dmax:
                        vals.append(round(d, 4))
        return sorted(vals)

    bonds = {
        "C=C_butadiene_A": find_bond(r["C4H6"]["atoms"], "C", "C", 1.40),
        "C=C_acrylonitrile_A": find_bond(r["C3H3N"]["atoms"], "C", "C", 1.40),
        "C#N_acrylonitrile_A": find_bond(r["C3H3N"]["atoms"], "C", "N", 1.25),
        "C=C_product_eq_A": find_bond(r["C7H9N_eq"]["atoms"], "C", "C", 1.40),
        "C#N_product_eq_A": find_bond(r["C7H9N_eq"]["atoms"], "C", "N", 1.25),
    }

    print(f"\n=== Conformer Analysis (4-Cyanocyclohexene) ===")
    print(f"dE(ax - eq) = {dE_ax_eq_kj:+.2f} kJ/mol | dH(ax - eq) = {dH_ax_eq_kj:+.2f} kJ/mol | dG(ax - eq) = {to_kj(dG_ax_eq_eV):+.2f} kJ/mol")
    print(f"Boltzmann weights at 298.15 K: eq = {100*p_eq:.1f}%, ax = {100*p_ax:.1f}% (Lowest-H conformer: {best_key})")

    print(f"\n=== Diels-Alder Summary (MACE-OFF23 medium): C4H6 + C3H3N -> C7H9N ({best_key}) ===")
    print(f"Electronic dE_rxn  : {dE_elec:8.4f} eV  ({to_kj(dE_elec):8.2f} kJ/mol)")
    print(f"Zero-Point dZPE    : {dZPE:+8.4f} eV  ({to_kj(dZPE):+8.2f} kJ/mol)")
    print(f"ZPE-Corr dE_0K     : {dE_0K:8.4f} eV  ({to_kj(dE_0K):8.2f} kJ/mol)")
    print(f"Thermal dH_therm   : {dH_therm:+8.4f} eV  ({to_kj(dH_therm):+8.2f} kJ/mol)")
    print(f"Enthalpy drH_298K  : {dH_298:8.4f} eV  ({dH_kj:8.2f} kJ/mol | {to_kcal(dH_298):7.2f} kcal/mol)")
    print(f"Boltzmann drH_298K : {dH_298_boltz:8.4f} eV  ({to_kj(dH_298_boltz):8.2f} kJ/mol)")
    print(f"NIST/Pedley Ref    : {EXPT_DRH_KJ * (kJ / mol):8.4f} eV  ({EXPT_DRH_KJ:8.2f} kJ/mol)")
    print(f"Error vs. Ref      : {abs_err_kj:+8.2f} kJ/mol ({rel_err_pct:+.2f}%)")

    clean_species = {k: {kk: vv for kk, vv in v.items() if kk != "atoms"} for k, v in results.items()}
    payload = {
        "challenge": "Challenge_04a",
        "method": f"MACE-OFF23 ({model_variant})",
        "device": device,
        "versions": {"ase": ase.__version__, "mace": mace.__version__, "torch": torch.__version__},
        "reaction": "C4H6(g, 1,3-butadiene) + C3H3N(g, acrylonitrile) -> C7H9N(g, 4-cyanocyclohexene)",
        "primary_product_conformer": best_key,
        "conformer_analysis": {
            "dE_ax_minus_eq_kJ_mol": dE_ax_eq_kj,
            "dH_ax_minus_eq_kJ_mol": dH_ax_eq_kj,
            "dG_ax_minus_eq_kJ_mol": to_kj(dG_ax_eq_eV),
            "boltzmann_pop_eq": p_eq,
            "boltzmann_pop_ax": p_ax,
        },
        "species": clean_species,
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
            "drH_298K_eV": dH_298,
            "drH_298K_kJ_mol": dH_kj,
            "drH_298K_kcal_mol": to_kcal(dH_298),
            "drH_298K_boltz_kJ_mol": to_kj(dH_298_boltz),
            "expt_ref_kJ_mol": EXPT_DRH_KJ,
            "abs_error_kJ_mol": abs_err_kj,
            "rel_error_pct": rel_err_pct,
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_json = OUT_DIR / "diels_alder_acrylonitrile_mace.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved structured results to: {out_json} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

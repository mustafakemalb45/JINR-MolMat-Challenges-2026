#!/usr/bin/env python3
"""
Challenge 04a — Diels-Alder Cycloaddition via MOPAC (PM7)
=========================================================
Reaction: 1,3-butadiene (C4H6) + acrylonitrile (C3H3N) -> 4-cyanocyclohexene (C7H9N)
Official NIST/Pedley reference (298.15 K): -170.10 kJ/mol (-1.7630 eV, -40.65 kcal/mol)
Evaluates both equatorial and axial conformers of 4-cyanocyclohexene, saves optimization
trajectories and final geometries, and verifies stationary points via harmonic vibrations.
"""

import json
import os
import shutil
import time
from pathlib import Path

import numpy as np
import ase
from ase import Atoms
from ase.build import molecule
from ase.io import read, write
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.units import kJ, mol, kcal, invcm
from ase.calculators.mopac import MOPAC

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_mopac"
GEOM_DIR.mkdir(parents=True, exist_ok=True)
SCRATCH_DIR = OUT_DIR / "_tmp_mopac_ch04"
SCRATCH_DIR.mkdir(parents=True, exist_ok=True)

METHOD = "PM7"
EXPT_DHF = {"C4H6": +110.0, "C3H3N": +180.6, "C7H9N": +120.5}
EXPT_DRH_KJ = -170.10
NULL_DEV = "NUL" if os.name == "nt" else "/dev/null"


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


def make_mopac_calc(label: str) -> MOPAC:
    return MOPAC(
        label=str(SCRATCH_DIR / label),
        method=METHOD,
        task="1SCF GRADIENTS PRECISE",
        command=f"mopac PREFIX.mop > {NULL_DEV} 2>&1",
    )


def main():
    t0 = time.perf_counter()
    print("=== Challenge 04a: Diels-Alder Cycloaddition (MOPAC PM7) ===")
    print("Reaction           : C4H6(1,3-butadiene) + C3H3N(acrylonitrile) -> C7H9N(4-cyanocyclohexene)")
    to_kj = lambda e: float(e / (kJ / mol))

    species_list = [
        ("C4H6",     "1,3-butadiene"),
        ("C3H3N",    "acrylonitrile"),
        ("C7H9N_eq", "4-CN-cyclohexene eq"),
        ("C7H9N_ax", "4-CN-cyclohexene ax"),
    ]

    results = {}
    summary_species = {}
    for label, disp in species_list:
        atoms = build_species(label)
        atoms.pbc = False
        calc = make_mopac_calc(f"mopac_opt_{label}")
        atoms.calc = calc
        traj_file = GEOM_DIR / f"{label}_mopac_opt.traj"
        opt = BFGS(atoms, logfile=None, trajectory=str(traj_file))
        opt.run(fmax=5e-4)
        _ = atoms.get_potential_energy()
        dhf_ev = float(calc.get_final_heat_of_formation())
        f_res = float(np.abs(atoms.get_forces()).max())
        write(GEOM_DIR / f"{label}_mopac_opt.xyz", atoms)

        # Stationary-point verification via vibrations
        vib_dir = SCRATCH_DIR / f"vib_{label}"
        if vib_dir.exists():
            shutil.rmtree(vib_dir)
        atoms.calc = make_mopac_calc(f"mopac_vib_{label}")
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

        results[label] = {"atoms": atoms, "dhf_ev": dhf_ev, "dhf_kj": to_kj(dhf_ev)}
        summary_species[label] = {
            "formula": atoms.get_chemical_formula(),
            "n_atoms": len(atoms),
            "bfgs_steps": opt.nsteps,
            "max_residual_force_eV_A": f_res,
            "dHf_298K_eV": dhf_ev,
            "dHf_298K_kJ_mol": to_kj(dhf_ev),
            "n_imaginary_modes": n_imag,
            "lowest_5_freqs_cm1": [round(x, 2) for x in freqs[:5]],
        }
        print(f"[{label:<8} ({disp:<19})] steps={opt.nsteps:<3} | fmax={f_res:.2e} | dHf_298K={to_kj(dhf_ev):+8.2f} kJ/mol | n_imag={n_imag}")

    best_key = "C7H9N_eq" if results["C7H9N_eq"]["dhf_kj"] <= results["C7H9N_ax"]["dhf_kj"] else "C7H9N_ax"
    d_ax_eq = results["C7H9N_ax"]["dhf_kj"] - results["C7H9N_eq"]["dhf_kj"]
    dr_H = results[best_key]["dhf_kj"] - (results["C4H6"]["dhf_kj"] + results["C3H3N"]["dhf_kj"])
    abs_err = dr_H - EXPT_DRH_KJ
    rel_err = 100.0 * abs_err / abs(EXPT_DRH_KJ)

    print(f"\ndHf(ax - eq) = {d_ax_eq:+.2f} kJ/mol | Lower-energy half-chair conformer: {best_key}")
    print(f"Reaction drH_298K (PM7) = {dr_H:+8.2f} kJ/mol ({dr_H * (kJ / mol):+.4f} eV) [Course Ref: {EXPT_DRH_KJ:.2f} kJ/mol]")
    print(f"Error vs. Course Ref.   = {abs_err:+8.2f} kJ/mol ({rel_err:+.2f}%)")

    shutil.rmtree(SCRATCH_DIR, ignore_errors=True)
    payload = {
        "challenge": "Challenge_04a",
        "method": "MOPAC PM7",
        "versions": {"ase": ase.__version__, "mopac": "23.2.5"},
        "reaction": "C4H6(g, 1,3-butadiene) + C3H3N(g, acrylonitrile) -> C7H9N(g, 4-cyanocyclohexene)",
        "primary_product_conformer": best_key,
        "conformer_dHf_ax_minus_eq_kJ_mol": d_ax_eq,
        "species": summary_species,
        "energetics": {
            "drH_298K_kJ_mol": dr_H,
            "drH_298K_eV": float(dr_H * (kJ / mol)),
            "drH_298K_kcal_mol": float(dr_H * (kJ / mol) / (kcal / mol)),
            "expt_ref_kJ_mol": EXPT_DRH_KJ,
            "abs_error_kJ_mol": abs_err,
            "rel_error_pct": rel_err,
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_json = OUT_DIR / "diels_alder_acrylonitrile_mopac.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved structured results to: {out_json} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

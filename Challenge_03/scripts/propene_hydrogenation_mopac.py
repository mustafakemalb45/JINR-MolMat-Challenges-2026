#!/usr/bin/env python3
"""
Challenge 03 — Gas-Phase Propene Hydrogenation Enthalpy via MOPAC (PM7)
=======================================================================
Reaction: C3H6(g, propene) + H2(g) -> C3H8(g, propane)
Official NIST reference (298.15 K): -125.11 kJ/mol (-1.2967 eV, -29.90 kcal/mol)
Reports BOTH raw PM7 dHf(H2) (illustrating the known NDDO H2 artifact) AND standard
elemental reference state dHf(H2, 298.15 K) = 0.00 kJ/mol.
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
SCRATCH_DIR = OUT_DIR / "_tmp_mopac_ch03"
SCRATCH_DIR.mkdir(parents=True, exist_ok=True)

METHOD = "PM7"
EXPT_DHF = {"H2": 0.00, "C3H6": +20.41, "C3H8": -104.70}
EXPT_DH_KJ = -125.11
NULL_DEV = "NUL" if os.name == "nt" else "/dev/null"


def make_mopac_calc(label: str) -> MOPAC:
    return MOPAC(
        label=str(SCRATCH_DIR / label),
        method=METHOD,
        task="1SCF GRADIENTS PRECISE",
        command=f"mopac PREFIX.mop > {NULL_DEV} 2>&1",
    )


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
    specs = {
        "H2":   ("H2",      "linear"),
        "C3H6": ("C3H6_Cs", "nonlinear"),
        "C3H8": ("C3H8",    "nonlinear"),
    }

    print("=== Challenge 03: Propene Hydrogenation Enthalpy (MOPAC PM7) ===")
    print("Reaction           : C3H6(g, propene) + H2(g) -> C3H8(g, propane)")
    to_kj = lambda e: float(e / (kJ / mol))

    results = {}
    summary_species = {}
    for label, (g2_name, geom) in specs.items():
        atoms = molecule(g2_name)
        atoms.pbc = False
        calc = make_mopac_calc(f"mopac_opt_{label}")
        atoms.calc = calc
        opt = BFGS(atoms, logfile=None)
        opt.run(fmax=5e-4)
        _ = atoms.get_potential_energy()
        dhf_ev = float(calc.get_final_heat_of_formation())
        f_res = float(np.abs(atoms.get_forces()).max())
        write(GEOM_DIR / f"{label}_mopac_pm7_opt.xyz", atoms)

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
        zpe = eck["zpe_projected_eV"]

        results[label] = {"atoms": atoms, "dhf_ev": dhf_ev, "dhf_kj": to_kj(dhf_ev)}
        summary_species[label] = {
            "g2_name": g2_name,
            "formula": atoms.get_chemical_formula(),
            "n_atoms": len(atoms),
            "bfgs_steps": opt.nsteps,
            "max_residual_force_eV_A": f_res,
            "dHf_298K_eV": dhf_ev,
            "dHf_298K_kJ_mol": to_kj(dhf_ev),
            "expt_dHf_kJ_mol": EXPT_DHF[label],
            "ZPE_info_only_eV": zpe,
            "n_imaginary_modes": n_imag,
            "frequencies_cm1": [round(x, 2) for x in freqs],
        }
        print(f"[{label:<4}] steps={opt.nsteps:<2} | fmax={f_res:.2e} | dHf_298K={to_kj(dhf_ev):+8.2f} kJ/mol (Expt: {EXPT_DHF[label]:+7.2f}) | n_imag={n_imag}")

    d = {k: v["dhf_kj"] for k, v in results.items()}
    dh_raw_kj = d["C3H8"] - (d["C3H6"] + d["H2"])
    dh_ref_kj = d["C3H8"] - (d["C3H6"] + 0.0)

    bonds = {
        "H-H_in_H2_A": round(float(results["H2"]["atoms"].get_distance(0, 1)), 4),
        "CC_in_C3H6_A": get_cc_bonds(results["C3H6"]["atoms"]),
        "CC_in_C3H8_A": get_cc_bonds(results["C3H8"]["atoms"]),
    }

    print("\n=== Propene Hydrogenation Summary (MOPAC PM7) ===")
    print(f"dH_298K (raw H2)   : {dh_raw_kj:+8.2f} kJ/mol  | err={dh_raw_kj - EXPT_DH_KJ:+.2f} kJ/mol")
    print(f"dH_298K (dHf_H2=0) : {dh_ref_kj:+8.2f} kJ/mol  | err={dh_ref_kj - EXPT_DH_KJ:+.2f} kJ/mol ({100*(dh_ref_kj - EXPT_DH_KJ)/abs(EXPT_DH_KJ):+.2f}%)")
    print(f"NIST Expt Ref      : {EXPT_DH_KJ:+8.2f} kJ/mol")

    sample_dir = OUT_DIR / "mopac_raw_samples"
    sample_dir.mkdir(exist_ok=True)
    for sp in ("H2", "C3H6", "C3H8"):
        for ext in (".mop", ".out"):
            src = SCRATCH_DIR / f"mopac_opt_{sp}{ext}"
            if src.exists():
                shutil.copy2(src, sample_dir / src.name)
    shutil.rmtree(SCRATCH_DIR, ignore_errors=True)

    payload = {
        "challenge": "Challenge_03",
        "method": "MOPAC PM7",
        "versions": {"ase": ase.__version__, "mopac": "23.2.5"},
        "reaction": "C3H6(g, propene) + H2(g) -> C3H8(g, propane)",
        "species": summary_species,
        "bond_lengths": bonds,
        "energetics": {
            "dH_298K_raw_H2_kJ_mol": dh_raw_kj,
            "dH_298K_ref_H2_kJ_mol": dh_ref_kj,
            "dH_298K_ref_H2_eV": float(dh_ref_kj * (kJ / mol)),
            "dH_298K_ref_H2_kcal_mol": float(dh_ref_kj * (kJ / mol) / (kcal / mol)),
            "expt_ref_kJ_mol": EXPT_DH_KJ,
            "abs_error_raw_kJ_mol": dh_raw_kj - EXPT_DH_KJ,
            "abs_error_ref_kJ_mol": dh_ref_kj - EXPT_DH_KJ,
            "rel_error_ref_pct": 100.0 * (dh_ref_kj - EXPT_DH_KJ) / abs(EXPT_DH_KJ),
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_json = OUT_DIR / "propene_hydrogenation_mopac.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved structured results to: {out_json} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

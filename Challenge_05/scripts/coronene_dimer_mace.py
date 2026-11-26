#!/usr/bin/env python3
"""
Challenge 05 — Coronene Dimer (C48H24) Fine-Grid PES via MACE Models
====================================================================
High-resolution 47-point intermolecular z-scan (2.80 A to 10.00 A, with
0.025 A resolution across the equilibrium well 3.20-3.60 A) for:
  1. MACE-OFF23 (medium, native wB97M-D3(BJ) training)
  2. MACE-MP-0 (medium, dispersion=False / bare PBE)
  3. MACE-MP-0 (medium, dispersion=True / PBE + D3 via torch-dftd)
Slip-stacked geometry: slip_x = 1.42 A (AB-graphite offset).
Reference benchmark: CCSD(T)/CBS & FN-DMC (z_eq ~ 3.38 A, E_int ~ -81.6 to -85.8 kJ/mol).
"""

import csv
import json
import os
import time
from pathlib import Path

os.environ.setdefault("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD", "1")

import numpy as np
import torch
import ase
import mace
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from ase import Atoms
from ase.io import write
from ase.optimize import BFGS
from ase.units import kJ, mol
from mace.calculators import mace_off, mace_mp

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_mace"
GEOM_DIR.mkdir(parents=True, exist_ok=True)

# Unified 47-point fine z-grid shared identically across MACE, MOPAC, and GFN2-xTB
Z_GRID = [
    2.80, 2.90, 3.00, 3.05, 3.10, 3.15,
    3.20, 3.225, 3.25, 3.275, 3.30, 3.325, 3.35, 3.375, 3.40,
    3.425, 3.45, 3.475, 3.50, 3.525, 3.55, 3.575, 3.60,
    3.65, 3.70, 3.75, 3.80, 3.85, 3.90, 3.95, 4.00,
    4.10, 4.20, 4.30, 4.40, 4.50, 4.75, 5.00, 5.25, 5.50,
    6.00, 6.50, 7.00, 7.50, 8.00, 9.00, 10.00,
]


def build_coronene():
    """Build planar D6h coronene (C24H12, 36 atoms) in the xy-plane."""
    r_c_inner, r_c_spoke, r_c_rim, r_h = 1.425, 2.845, 3.685, 4.765
    symbols, positions = [], []
    for k in range(6):
        ang = np.deg2rad(60 * k)
        symbols.append("C")
        positions.append([r_c_inner * np.cos(ang), r_c_inner * np.sin(ang), 0.0])
    for k in range(6):
        ang = np.deg2rad(60 * k)
        symbols.append("C")
        positions.append([r_c_spoke * np.cos(ang), r_c_spoke * np.sin(ang), 0.0])
    for k in range(6):
        for offset in (-19.1, +19.1):
            ang = np.deg2rad(60 * k + offset)
            symbols.append("C")
            positions.append([r_c_rim * np.cos(ang), r_c_rim * np.sin(ang), 0.0])
    for k in range(6):
        for offset in (-19.1, +19.1):
            ang = np.deg2rad(60 * k + offset)
            symbols.append("H")
            positions.append([r_h * np.cos(ang), r_h * np.sin(ang), 0.0])
    atoms = Atoms(symbols=symbols, positions=positions)
    atoms.center(vacuum=15.0)
    return atoms


def evaluate_vdw_curve(label, tag, calc, slip_x=1.42):
    print(f"\n--- {label} ---")
    monomer = build_coronene()
    monomer.calc = calc
    opt = BFGS(monomer, trajectory=str(GEOM_DIR / f"{tag}_monomer_opt.traj"), logfile=None)
    opt.run(fmax=0.005)
    e_mono = float(monomer.get_potential_energy())
    f_res = float(np.abs(monomer.get_forces()).max())
    write(GEOM_DIR / f"{tag}_monomer_opt.xyz", monomer)
    print(f"Relaxed Monomer E  : {e_mono:.6f} eV (36 atoms, BFGS steps={opt.nsteps}, fmax={f_res:.2e} eV/A)")

    print(f"{'z (A)':>8} | {'E_int (eV)':>12} | {'E_int (kJ/mol)':>15}")
    print("-" * 42)

    scan_frames = []
    rows = []
    min_z, min_e_kj, best_dimer = None, 1e9, None

    for z in Z_GRID:
        top = monomer.copy()
        top.translate([slip_x, 0.0, z])
        dimer = monomer + top
        dimer.center(vacuum=15.0)
        dimer.calc = calc

        e_dimer = float(dimer.get_potential_energy())
        e_int_ev = e_dimer - 2.0 * e_mono
        e_int_kj = float(e_int_ev / (kJ / mol))
        print(f"{z:8.3f} | {e_int_ev:+12.6f} | {e_int_kj:+15.3f}")

        rows.append({"z_A": z, "E_dimer_eV": e_dimer, "E_int_eV": e_int_ev, "E_int_kJ_mol": e_int_kj})
        frame = dimer.copy()
        frame.info["z_angstrom"] = z
        frame.info["E_int_eV"] = e_int_ev
        frame.info["E_int_kJ_mol"] = e_int_kj
        scan_frames.append(frame)

        if e_int_kj < min_e_kj:
            min_e_kj = e_int_kj
            min_z = z
            best_dimer = frame.copy()

    # Cubic-spline refinement of equilibrium minimum
    z_arr = np.array([r["z_A"] for r in rows])
    e_arr = np.array([r["E_int_kJ_mol"] for r in rows])
    cs = CubicSpline(z_arr, e_arr)
    res_sp = minimize_scalar(cs, bounds=(max(2.9, min_z - 0.15), min(4.5, min_z + 0.15)), method="bounded")
    z_spline = float(res_sp.x)
    e_spline = float(res_sp.fun)
    curv_kj_A2 = float(cs(z_spline, 2))

    write(GEOM_DIR / f"{tag}_dimer_zscan.traj", scan_frames)
    write(GEOM_DIR / f"{tag}_dimer_eq_z{min_z:.3f}A.xyz", best_dimer)

    csv_path = OUT_DIR / f"{tag}_pes.csv"
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["z_A", "E_dimer_eV", "E_int_eV", "E_int_kJ_mol"])
        w.writeheader()
        w.writerows(rows)

    print(
        f"=> Grid minimum   : z = {min_z:.3f} A, E_int = {min_e_kj:+.3f} kJ/mol | "
        f"Spline minimum : z = {z_spline:.4f} A, E_int = {e_spline:+.3f} kJ/mol (k = {curv_kj_A2:.1f} kJ/(mol A^2))"
    )
    return {
        "label": label,
        "tag": tag,
        "monomer_E_eV": e_mono,
        "monomer_bfgs_steps": opt.nsteps,
        "monomer_fmax_eV_A": f_res,
        "grid_min_z_A": min_z,
        "grid_min_E_int_kJ_mol": min_e_kj,
        "spline_min_z_A": round(z_spline, 4),
        "spline_min_E_int_kJ_mol": round(e_spline, 3),
        "well_curvature_kJ_mol_A2": round(curv_kj_A2, 2),
        "E_at_5.0A_kJ_mol": next(r["E_int_kJ_mol"] for r in rows if abs(r["z_A"] - 5.0) < 1e-6),
        "E_at_6.0A_kJ_mol": next(r["E_int_kJ_mol"] for r in rows if abs(r["z_A"] - 6.0) < 1e-6),
        "E_at_8.0A_kJ_mol": next(r["E_int_kJ_mol"] for r in rows if abs(r["z_A"] - 8.0) < 1e-6),
        "E_at_10.0A_kJ_mol": next(r["E_int_kJ_mol"] for r in rows if abs(r["z_A"] - 10.0) < 1e-6),
        "n_points": len(rows),
        "csv_file": csv_path.name,
    }


def main():
    t0 = time.perf_counter()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print("=" * 68)
    print("  Challenge 05: Coronene Dimer Fine-Grid PES (MACE Suite, 47 pts)")
    print("=" * 68)
    print(f"Compute Device : {device} (PyTorch {torch.__version__}, MACE {mace.__version__})")

    summary = {"device": device, "n_z_points": len(Z_GRID), "z_grid": Z_GRID, "methods": {}}

    calc_off = mace_off(model="medium", device=device, default_dtype="float64")
    summary["methods"]["mace_off23"] = evaluate_vdw_curve(
        "MACE-OFF23 (medium, native wB97M-D3BJ)", "mace_off23", calc_off
    )

    calc_mp_nod3 = mace_mp(model="medium", dispersion=False, device=device, default_dtype="float64")
    summary["methods"]["mace_mp0_nod3"] = evaluate_vdw_curve(
        "MACE-MP-0 (medium, dispersion=False / bare PBE)", "mace_mp0_nod3", calc_mp_nod3
    )

    calc_mp_d3 = mace_mp(model="medium", dispersion=True, device=device, default_dtype="float64")
    summary["methods"]["mace_mp0_d3"] = evaluate_vdw_curve(
        "MACE-MP-0 (medium, dispersion=True / PBE+D3)", "mace_mp0_d3", calc_mp_d3
    )

    summary["elapsed_s"] = round(time.perf_counter() - t0, 2)
    out_json = OUT_DIR / "coronene_dimer_mace.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== MACE Coronene Dimer Summary ===")
    for k, v in summary["methods"].items():
        print(f"  {v['label']:<48} | z_eq = {v['spline_min_z_A']:.4f} A | E_int = {v['spline_min_E_int_kJ_mol']:+8.2f} kJ/mol")
    print(f"Saved summary to: {out_json} ({summary['elapsed_s']} s)")


if __name__ == "__main__":
    main()

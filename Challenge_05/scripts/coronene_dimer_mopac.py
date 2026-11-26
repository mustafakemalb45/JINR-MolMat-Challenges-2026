#!/usr/bin/env python3
"""
Challenge 05 — Coronene Dimer (C48H24) Fine-Grid PES via MOPAC (PM7 & PM6-D3H4)
===============================================================================
Uses the exact same 47-point fine intermolecular z-grid (2.80 A to 10.00 A,
0.025 A step across 3.20-3.60 A) as the MACE and GFN2-xTB scripts.
"""

import csv
import json
import os
import shutil
import time
from pathlib import Path

import numpy as np
import ase
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from ase import Atoms
from ase.io import write
from ase.optimize import BFGS
from ase.units import kJ, mol
from ase.calculators.mopac import MOPAC

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_mopac"
GEOM_DIR.mkdir(parents=True, exist_ok=True)
SCRATCH_DIR = OUT_DIR / "_tmp_mopac_ch05"
SCRATCH_DIR.mkdir(parents=True, exist_ok=True)

NULL_DEV = "NUL" if os.name == "nt" else "/dev/null"

Z_GRID = [
    2.80, 2.90, 3.00, 3.05, 3.10, 3.15,
    3.20, 3.225, 3.25, 3.275, 3.30, 3.325, 3.35, 3.375, 3.40,
    3.425, 3.45, 3.475, 3.50, 3.525, 3.55, 3.575, 3.60,
    3.65, 3.70, 3.75, 3.80, 3.85, 3.90, 3.95, 4.00,
    4.10, 4.20, 4.30, 4.40, 4.50, 4.75, 5.00, 5.25, 5.50,
    6.00, 6.50, 7.00, 7.50, 8.00, 9.00, 10.00,
]


def build_coronene():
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
    atoms.pbc = False
    return atoms


def make_mopac_calc(label, method):
    return MOPAC(
        label=str(SCRATCH_DIR / label),
        method=method,
        task="1SCF GRADIENTS PRECISE",
        command=f"mopac PREFIX.mop > {NULL_DEV} 2>&1",
    )


def evaluate_mopac_vdw(method, tag, slip_x=1.42):
    print(f"\n--- MOPAC ({method}) ---")
    monomer = build_coronene()
    calc_mono = make_mopac_calc(f"tmp_{tag}_mono", method)
    monomer.calc = calc_mono
    opt = BFGS(monomer, trajectory=str(GEOM_DIR / f"{tag}_monomer_opt.traj"), logfile=None)
    opt.run(fmax=0.005)
    _ = monomer.get_potential_energy()
    e_mono = float(calc_mono.get_final_heat_of_formation())
    f_res = float(np.abs(monomer.get_forces()).max())
    write(GEOM_DIR / f"{tag}_monomer_opt.xyz", monomer)
    print(f"Relaxed Monomer dHf: {e_mono / (kJ / mol):+.2f} kJ/mol (36 atoms, BFGS steps={opt.nsteps}, fmax={f_res:.2e})")

    rows, scan_frames = [], []
    min_z, min_e_kj, best_dimer = None, 1e9, None

    for z in Z_GRID:
        top = monomer.copy()
        top.translate([slip_x, 0.0, z])
        dimer = monomer + top
        dimer.pbc = False
        calc_dimer = make_mopac_calc(f"tmp_{tag}_dimer", method)
        dimer.calc = calc_dimer
        _ = dimer.get_potential_energy()
        e_dimer = float(calc_dimer.get_final_heat_of_formation())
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
            min_e_kj, min_z, best_dimer = e_int_kj, z, frame.copy()

    z_arr = np.array([r["z_A"] for r in rows])
    e_arr = np.array([r["E_int_kJ_mol"] for r in rows])
    cs = CubicSpline(z_arr, e_arr)
    res_sp = minimize_scalar(cs, bounds=(max(2.9, min_z - 0.15), min(4.5, min_z + 0.15)), method="bounded")
    z_spline, e_spline = float(res_sp.x), float(res_sp.fun)
    curv_kj_A2 = float(cs(z_spline, 2))

    write(GEOM_DIR / f"{tag}_dimer_zscan.traj", scan_frames)
    write(GEOM_DIR / f"{tag}_dimer_eq_z{min_z:.3f}A.xyz", best_dimer)

    csv_path = OUT_DIR / f"{tag}_pes.csv"
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["z_A", "E_dimer_eV", "E_int_eV", "E_int_kJ_mol"])
        w.writeheader()
        w.writerows(rows)

    print(f"=> Grid min: z={min_z:.3f} A, E={min_e_kj:+.3f} kJ/mol | Spline min: z={z_spline:.4f} A, E={e_spline:+.3f} kJ/mol")
    return {
        "label": f"MOPAC ({method})",
        "tag": tag,
        "monomer_dHf_kJ_mol": float(e_mono / (kJ / mol)),
        "monomer_bfgs_steps": opt.nsteps,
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
    print("=" * 68)
    print("  Challenge 05: Coronene Dimer Fine-Grid PES (MOPAC PM7 & PM6-D3H4)")
    print("=" * 68)
    summary = {"n_z_points": len(Z_GRID), "z_grid": Z_GRID, "methods": {}}
    summary["methods"]["mopac_pm7"] = evaluate_mopac_vdw("PM7", "mopac_pm7")
    summary["methods"]["mopac_pm6_d3h4"] = evaluate_mopac_vdw("PM6-D3H4", "mopac_pm6_d3h4")
    shutil.rmtree(SCRATCH_DIR, ignore_errors=True)
    summary["elapsed_s"] = round(time.perf_counter() - t0, 2)
    out_json = OUT_DIR / "coronene_dimer_mopac.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved summary to: {out_json} ({summary['elapsed_s']} s)")


if __name__ == "__main__":
    main()

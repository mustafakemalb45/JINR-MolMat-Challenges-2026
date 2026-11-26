#!/usr/bin/env python3
"""
Challenge 05 — Coronene Dimer (C48H24) Fine-Grid PES via GFN2-xTB
=================================================================
Uses the exact same 47-point fine intermolecular z-grid (2.80 A to 10.00 A,
0.025 A step across 3.20-3.60 A) as the MACE and MOPAC scripts.
"""

import csv
import json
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
from xtb.ase.calculator import XTB

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_xtb"
GEOM_DIR.mkdir(parents=True, exist_ok=True)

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


def main():
    t0 = time.perf_counter()
    print("=" * 68)
    print("  Challenge 05: Coronene Dimer Fine-Grid PES (GFN2-xTB + D4, 47 pts)")
    print("=" * 68)
    calc = XTB(method="GFN2-xTB")

    monomer = build_coronene()
    monomer.calc = calc
    opt = BFGS(monomer, trajectory=str(GEOM_DIR / "gfn2_xtb_monomer_opt.traj"), logfile=None)
    opt.run(fmax=0.005)
    e_mono = float(monomer.get_potential_energy())
    f_res = float(np.abs(monomer.get_forces()).max())
    write(GEOM_DIR / "gfn2_xtb_monomer_opt.xyz", monomer)
    print(f"Relaxed Monomer E  : {e_mono:.6f} eV (36 atoms, BFGS steps={opt.nsteps}, fmax={f_res:.2e})")

    slip_x = 1.42
    rows, scan_frames = [], []
    min_z, min_e_kj, best_dimer = None, 1e9, None

    for z in Z_GRID:
        top = monomer.copy()
        top.translate([slip_x, 0.0, z])
        dimer = monomer + top
        dimer.pbc = False
        dimer.calc = XTB(method="GFN2-xTB")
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
            min_e_kj, min_z, best_dimer = e_int_kj, z, frame.copy()

    z_arr = np.array([r["z_A"] for r in rows])
    e_arr = np.array([r["E_int_kJ_mol"] for r in rows])
    cs = CubicSpline(z_arr, e_arr)
    res_sp = minimize_scalar(cs, bounds=(max(2.9, min_z - 0.15), min(4.5, min_z + 0.15)), method="bounded")
    z_spline, e_spline = float(res_sp.x), float(res_sp.fun)
    curv_kj_A2 = float(cs(z_spline, 2))

    write(GEOM_DIR / "gfn2_xtb_dimer_zscan.traj", scan_frames)
    write(GEOM_DIR / f"gfn2_xtb_dimer_eq_z{min_z:.3f}A.xyz", best_dimer)

    csv_path = OUT_DIR / "gfn2_xtb_pes.csv"
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["z_A", "E_dimer_eV", "E_int_eV", "E_int_kJ_mol"])
        w.writeheader()
        w.writerows(rows)

    print(f"\n=> Grid min: z={min_z:.3f} A, E={min_e_kj:+.3f} kJ/mol | Spline min: z={z_spline:.4f} A, E={e_spline:+.3f} kJ/mol")

    summary = {
        "n_z_points": len(Z_GRID),
        "z_grid": Z_GRID,
        "methods": {
            "gfn2_xtb": {
                "label": "GFN2-xTB (analytical D4)",
                "tag": "gfn2_xtb",
                "monomer_E_eV": e_mono,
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
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_json = OUT_DIR / "coronene_dimer_xtb.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Saved summary to: {out_json} ({summary['elapsed_s']} s)")


if __name__ == "__main__":
    main()

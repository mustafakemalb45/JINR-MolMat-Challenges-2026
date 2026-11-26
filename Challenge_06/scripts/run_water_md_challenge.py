#!/usr/bin/env python3
"""
Challenge 06 — Ambient Liquid Water NVT MD via MACE-OFF23 (small, CUDA GPU)
===========================================================================
Official Challenge 06 Requirements:
  1. Run the liquid water MD simulation 3 independent times (prod_steps = 4000, 2.00 ps each),
     extract observables (T, g_OO(r), r1, g(r1), D) and compare against experimental benchmarks.
  2. Increase prod_steps = 8000 (4.00 ps), run the MD simulator once, extract observables,
     and compare against experimental benchmarks and the 2.00 ps runs.

Additional rigorous MD diagnostics preserved:
  - Full thermodynamic logs (T, E_pot, E_kin, E_tot per frame)
  - Oxygen-oxygen g_OO(r), oxygen-hydrogen g_OH(r), hydrogen-hydrogen g_HH(r),
    first coordination number n_OO(r_min1)
  - Both single-origin MSD (exact official methodology) AND multiple-time-origin MSD
  - Yeh-Hummer finite-size diffusion correction estimate for L = 9.865 A
"""

import argparse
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
from ase import Atoms, units
from ase.build import molecule
from ase.constraints import FixCom
from ase.io import write
from ase.md.velocitydistribution import thermalize_momenta, Stationary
from ase.md.langevin import Langevin
from ase.geometry.rdf import get_rdf
from mace.calculators import mace_off

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def build_water_box(box_len, rng):
    grid = (4, 4, 2)
    water_box = Atoms(cell=[box_len, box_len, box_len], pbc=True)
    base_h2o = molecule("H2O")
    for ix in range(grid[0]):
        for iy in range(grid[1]):
            for iz in range(grid[2]):
                mol = base_h2o.copy()
                angles = rng.uniform(0, 360, size=3)
                mol.euler_rotate(phi=angles[0], theta=angles[1], psi=angles[2], center="COM")
                pos = np.array([
                    (ix + 0.5) * (box_len / grid[0]),
                    (iy + 0.5) * (box_len / grid[1]),
                    (iz + 0.5) * (box_len / grid[2]),
                ])
                mol.translate(pos - mol.get_center_of_mass())
                water_box += mol
    return water_box


def compute_multi_origin_msd(unwrapped, max_lag):
    """Compute time-origin-averaged MSD(lag) for lag = 0..max_lag."""
    n_frames = unwrapped.shape[0]
    msd_mo = np.zeros(max_lag + 1)
    for lag in range(1, max_lag + 1):
        disp = unwrapped[lag:] - unwrapped[:-lag]
        msd_mo[lag] = np.mean(np.sum(disp ** 2, axis=-1))
    return msd_mo


def run_single_md(run_name, seed, equil_steps, prod_steps, calc, box_len=9.865, dt_fs=0.5, sample_every=10):
    print("\n" + "=" * 72)
    print(f"  Run: {run_name} | seed={seed} | equil={equil_steps} steps | prod={prod_steps} steps")
    print("=" * 72)

    rng = np.random.default_rng(seed)
    water_box = build_water_box(box_len, rng)
    water_box.calc = calc

    T_target = 300.0
    thermalize_momenta(water_box, temperature_K=T_target, rng=rng)
    Stationary(water_box)
    water_box.set_constraint(FixCom())

    # Calculate exact mass density for verification
    total_mass_g = float(np.sum(water_box.get_masses())) / 6.02214076e23
    vol_cm3 = (box_len * 1e-8) ** 3
    density_g_cm3 = total_mass_g / vol_cm3

    dyn = Langevin(
        water_box,
        timestep=dt_fs * units.fs,
        temperature_K=T_target,
        friction=0.01 / units.fs,
        fixcm=False,
        rng=rng,
    )

    t0 = time.perf_counter()

    # Equilibration
    eq_temps = []
    eq_epot = []
    def log_eq():
        eq_temps.append(float(water_box.get_temperature()))
        eq_epot.append(float(water_box.get_potential_energy()))

    dyn.attach(log_eq, interval=sample_every)
    dyn.run(equil_steps)
    dyn.observers.clear()
    t_eq = time.perf_counter() - t0
    print(f"Equilibration done ({equil_steps*dt_fs/1000:.2f} ps) in {t_eq:.1f} s | Final T={eq_temps[-1]:.1f} K")

    # Production
    traj_frames = []
    prod_rows = []
    step_counter = [0]

    def record_frame():
        frame = water_box.copy()
        epot = float(water_box.get_potential_energy())
        ekin = float(water_box.get_kinetic_energy())
        temp = float(water_box.get_temperature())
        traj_frames.append(frame)
        prod_rows.append({
            "frame": len(traj_frames) - 1,
            "time_ps": round(step_counter[0] * dt_fs * 1e-3, 4),
            "T_K": round(temp, 3),
            "E_pot_eV": round(epot, 6),
            "E_kin_eV": round(ekin, 6),
            "E_tot_eV": round(epot + ekin, 6),
        })
        step_counter[0] += sample_every

    dyn.attach(record_frame, interval=sample_every)
    dyn.run(prod_steps)
    elapsed = time.perf_counter() - t0

    traj_path = OUT_DIR / f"{run_name}.traj"
    write(traj_path, traj_frames)

    thermo_csv = OUT_DIR / f"{run_name}_thermo.csv"
    with open(thermo_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["frame", "time_ps", "T_K", "E_pot_eV", "E_kin_eV", "E_tot_eV"])
        w.writeheader()
        w.writerows(prod_rows)

    temps = np.array([r["T_K"] for r in prod_rows])
    epots = np.array([r["E_pot_eV"] for r in prod_rows])
    ekins = np.array([r["E_kin_eV"] for r in prod_rows])
    # Effective N_dof = 3N - 3 (FixCom removes 3 translational DOF)
    n_dof = 3 * len(water_box) - 3
    sigma_T_theory = T_target * np.sqrt(2.0 / n_dof)

    # Radial Distribution Functions: g_OO, g_OH, g_HH
    rmax = 4.80
    nbins = 120
    rdf_oo_list, rdf_oh_list, rdf_hh_list = [], [], []
    r_grid = None
    for frame in traj_frames:
        g_oo_f, r_grid = get_rdf(frame, rmax=rmax, nbins=nbins, elements=(8, 8))
        g_oh_f, _ = get_rdf(frame, rmax=rmax, nbins=nbins, elements=(8, 1))
        g_hh_f, _ = get_rdf(frame, rmax=rmax, nbins=nbins, elements=(1, 1))
        rdf_oo_list.append(g_oo_f)
        rdf_oh_list.append(g_oh_f)
        rdf_hh_list.append(g_hh_f)

    g_oo = np.mean(rdf_oo_list, axis=0)
    g_oo_se = np.std(rdf_oo_list, axis=0) / np.sqrt(len(traj_frames))
    g_oh = np.mean(rdf_oh_list, axis=0)
    g_hh = np.mean(rdf_hh_list, axis=0)

    # First peak (2.4 < r < 3.3 A) and first minimum (3.0 < r < 3.9 A)
    mask_1st = (r_grid > 2.4) & (r_grid < 3.3)
    peak_idx = int(np.argmax(g_oo[mask_1st]))
    r1_sim = float(r_grid[mask_1st][peak_idx])
    g1_sim = float(g_oo[mask_1st][peak_idx])

    mask_min1 = (r_grid > r1_sim + 0.15) & (r_grid < 3.85)
    min1_idx = int(np.argmin(g_oo[mask_min1]))
    r_min1 = float(r_grid[mask_min1][min1_idx])
    g_min1 = float(g_oo[mask_min1][min1_idx])

    # Second peak (3.8 < r < 4.75 A)
    mask_2nd = (r_grid > 3.8) & (r_grid < 4.75)
    peak2_idx = int(np.argmax(g_oo[mask_2nd]))
    r2_sim = float(r_grid[mask_2nd][peak2_idx])
    g2_sim = float(g_oo[mask_2nd][peak2_idx])

    # First-shell coordination numbers (both standard fixed-cutoff 3.30 A and dynamic r_min1):
    # n_OO(R) = 4*pi*rho_O * integral_0^R r^2 g_OO(r) dr
    rho_o = 32.0 / (box_len ** 3)
    dr = float(r_grid[1] - r_grid[0])
    coord_mask_330 = r_grid <= 3.30
    n_coord_oo_r330 = float(4.0 * np.pi * rho_o * np.sum((r_grid[coord_mask_330] ** 2) * g_oo[coord_mask_330]) * dr)
    coord_mask_rmin1 = r_grid <= r_min1
    n_coord_oo_rmin1 = float(4.0 * np.pi * rho_o * np.sum((r_grid[coord_mask_rmin1] ** 2) * g_oo[coord_mask_rmin1]) * dr)

    rdf_csv = OUT_DIR / f"{run_name}_rdf.csv"
    with open(rdf_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["r_A", "g_OO", "g_OO_se", "g_OH", "g_HH"])
        for i in range(len(r_grid)):
            w.writerow([round(float(r_grid[i]), 5), round(float(g_oo[i]), 5), round(float(g_oo_se[i]), 5),
                        round(float(g_oh[i]), 5), round(float(g_hh[i]), 5)])

    # Unwrap Oxygen positions and compute MSD
    o_indices = [i for i, sym in enumerate(traj_frames[0].get_chemical_symbols()) if sym == "O"]
    pos_series = np.array([f.get_positions()[o_indices] for f in traj_frames])
    diffs = np.diff(pos_series, axis=0)
    diffs -= box_len * np.round(diffs / box_len)
    unwrapped = np.concatenate([pos_series[0:1], pos_series[0:1] + np.cumsum(diffs, axis=0)], axis=0)

    times_ps = np.arange(len(traj_frames)) * (sample_every * dt_fs * 1e-3)
    # 1) Official single-origin MSD (t >= 0.5 ps)
    msd_single = np.mean(np.sum((unwrapped - unwrapped[0]) ** 2, axis=-1), axis=1)
    fit_mask = times_ps >= 0.50
    slope_single, intercept_single = np.polyfit(times_ps[fit_mask], msd_single[fit_mask], 1)
    D_single = float((slope_single / 6.0) * 10.0)  # 10^-5 cm^2/s

    # 2) Multiple-time-origin MSD (up to half trajectory length for statistical reliability)
    max_lag = len(traj_frames) // 2
    msd_mo = compute_multi_origin_msd(unwrapped, max_lag)
    times_mo = np.arange(max_lag + 1) * (sample_every * dt_fs * 1e-3)
    fit_mask_mo = (times_mo >= 0.40) & (times_mo <= times_mo[-1])
    slope_mo, intercept_mo = np.polyfit(times_mo[fit_mask_mo], msd_mo[fit_mask_mo], 1)
    D_mo = float((slope_mo / 6.0) * 10.0)  # 10^-5 cm^2/s

    # Yeh-Hummer finite-size correction: dD_YH = k_B * T * xi / (6 * pi * eta * L)
    # At 300 K, eta_expt = 0.854 mPa*s, xi = 2.837297, L = 9.865 A -> dD_YH ~ 0.74 x 10^-5 cm^2/s
    kB_SI = 1.380649e-23
    eta_water = 0.854e-3  # Pa*s at 300 K
    xi_cubic = 2.837297
    dD_yh = (kB_SI * T_target * xi_cubic / (6.0 * np.pi * eta_water * (box_len * 1e-10))) * 1e9  # 10^-5 cm^2/s

    msd_csv = OUT_DIR / f"{run_name}_msd.csv"
    with open(msd_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["time_ps", "msd_single_A2", "msd_multi_origin_A2"])
        for i in range(len(times_ps)):
            mo_val = round(float(msd_mo[i]), 6) if i <= max_lag else ""
            w.writerow([round(float(times_ps[i]), 4), round(float(msd_single[i]), 6), mo_val])

    speed = (equil_steps + prod_steps) / elapsed
    print(f"Completed in {elapsed:.1f} s ({speed:.1f} steps/s) | n_frames={len(traj_frames)}")
    print(f"Density                      : {density_g_cm3:.4f} g/cm^3")
    print(f"Production Temperature       : {np.mean(temps):.2f} +/- {np.std(temps):.2f} K (theory sigma_T = {sigma_T_theory:.2f} K)")
    print(f"1st O-O Peak Position r1     : {r1_sim:.3f} A (Expt: 2.80 A)")
    print(f"1st O-O Peak Height g(r1)    : {g1_sim:.3f}   (Expt: 2.57 - 2.80)")
    print(f"1st O-O Min (r_min1, g_min1) : {r_min1:.3f} A, {g_min1:.3f} | n_OO(<=3.30 A) = {n_coord_oo_r330:.3f} | n_OO(<=r_min1) = {n_coord_oo_rmin1:.3f}")
    print(f"2nd O-O Peak (r2, g2)        : {r2_sim:.3f} A, {g2_sim:.3f}")
    print(f"D (official single-origin)   : {D_single:.3f} x 10^-5 cm^2/s (Expt NMR: 2.30)")
    print(f"D (multi-origin MSD)         : {D_mo:.3f} x 10^-5 cm^2/s (YH-corrected: {D_mo + dD_yh:.3f})")

    return {
        "run_name": run_name,
        "seed": seed,
        "n_molecules": 32,
        "n_atoms": len(water_box),
        "box_len_A": box_len,
        "density_g_cm3": round(density_g_cm3, 5),
        "dt_fs": dt_fs,
        "equil_steps": equil_steps,
        "equil_ps": equil_steps * dt_fs * 1e-3,
        "prod_steps": prod_steps,
        "prod_ps": prod_steps * dt_fs * 1e-3,
        "sample_every": sample_every,
        "n_frames": len(traj_frames),
        "elapsed_s": round(elapsed, 2),
        "steps_per_s": round(speed, 2),
        "T_mean_K": round(float(np.mean(temps)), 3),
        "T_std_K": round(float(np.std(temps)), 3),
        "T_theory_std_K": round(float(sigma_T_theory), 3),
        "E_pot_mean_eV": round(float(np.mean(epots)), 5),
        "E_pot_std_eV": round(float(np.std(epots)), 5),
        "E_kin_mean_eV": round(float(np.mean(ekins)), 5),
        "r1_A": round(r1_sim, 4),
        "g1": round(g1_sim, 4),
        "r_min1_A": round(r_min1, 4),
        "g_min1": round(g_min1, 4),
        "n_coord_OO_r330A": round(n_coord_oo_r330, 3),
        "n_coord_OO_rmin1": round(n_coord_oo_rmin1, 3),
        "r2_A": round(r2_sim, 4),
        "g2": round(g2_sim, 4),
        "D_single_origin_1e-5_cm2_s": round(D_single, 4),
        "D_multi_origin_1e-5_cm2_s": round(D_mo, 4),
        "dD_yeh_hummer_1e-5_cm2_s": round(float(dD_yh), 4),
        "D_mo_yh_corrected_1e-5_cm2_s": round(float(D_mo + dD_yh), 4),
        "msd_single_fit": {"slope_A2_ps": round(float(slope_single), 5), "intercept_A2": round(float(intercept_single), 5)},
        "msd_mo_fit": {"slope_A2_ps": round(float(slope_mo), 5), "intercept_A2": round(float(intercept_mo), 5)},
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["all", "3x4000", "8000"], default="all")
    args = parser.parse_args()

    device = "cuda" if torch.cuda.is_available() else "cpu"
    print("=" * 72)
    print("  Challenge 06: Ambient Liquid Water NVT MD (MACE-OFF23 small, GPU)")
    print("=" * 72)
    print(f"Device: {device} ({torch.cuda.get_device_name(0) if device=='cuda' else 'CPU'}) | PyTorch {torch.__version__} | MACE {mace.__version__}")

    calc = mace_off(model="small", device=device, default_dtype="float32")

    runs = []
    if args.mode in ("all", "3x4000"):
        runs.append(run_single_md("run1_4000_seed42",   seed=42,   equil_steps=1000, prod_steps=4000, calc=calc))
        runs.append(run_single_md("run2_4000_seed137",  seed=137,  equil_steps=1000, prod_steps=4000, calc=calc))
        runs.append(run_single_md("run3_4000_seed2026", seed=2026, equil_steps=1000, prod_steps=4000, calc=calc))
    if args.mode in ("all", "8000"):
        runs.append(run_single_md("run4_8000_seed42",   seed=42,   equil_steps=1000, prod_steps=8000, calc=calc))

    runs_4k = [r for r in runs if r["prod_steps"] == 4000]
    ensemble_4k = {}
    if runs_4k:
        for key in ["T_mean_K", "r1_A", "g1", "n_coord_OO_r330A", "n_coord_OO_rmin1", "D_single_origin_1e-5_cm2_s", "D_multi_origin_1e-5_cm2_s", "D_mo_yh_corrected_1e-5_cm2_s"]:
            vals = [r[key] for r in runs_4k]
            ensemble_4k[key] = {
                "mean": round(float(np.mean(vals)), 4),
                "std": round(float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0, 4),
                "min": round(float(np.min(vals)), 4),
                "max": round(float(np.max(vals)), 4),
            }

    out = {
        "challenge": "Challenge_06",
        "model": "MACE-OFF23 (small, float32)",
        "device": device,
        "gpu_name": torch.cuda.get_device_name(0) if device == "cuda" else None,
        "versions": {"ase": ase.__version__, "mace": mace.__version__, "torch": torch.__version__},
        "experimental_reference": {
            "T_K": 298.15,
            "r1_A": 2.80,
            "g1_range": [2.57, 2.80],
            "D_NMR_1e-5_cm2_s": 2.30,
            "n_coord_OO_range": [4.3, 4.7],
        },
        "runs": runs,
        "ensemble_3x4000": ensemble_4k,
    }

    out_json = OUT_DIR / "water_md_challenge_summary.json"
    out_json.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved master summary to: {out_json}")


if __name__ == "__main__":
    main()

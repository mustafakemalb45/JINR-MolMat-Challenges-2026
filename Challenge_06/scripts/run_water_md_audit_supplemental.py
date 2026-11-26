#!/usr/bin/env python3
"""
Challenge 06 — Supplemental Audit Diagnostic MD Trajectory
==========================================================
Preserves all 4 instructor-required trajectories untouched and runs ONE
supplemental diagnostic trajectory on the RTX 5090 GPU to quantify:
  1. Equilibration completeness: equil_steps = 4000 (2.00 ps) vs 1000 (0.50 ps)
  2. Thermostat friction impact: Langevin friction gamma = 0.001 fs^-1 (tau = 1.0 ps)
     vs instructor gamma = 0.01 fs^-1 (tau = 0.1 ps)
  3. Diffusive-regime convergence (log-log slope alpha -> 1.0) over prod_steps = 16000 (8.00 ps)
"""

import csv
import json
import os
import time
from pathlib import Path

os.environ.setdefault("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD", "1")

import numpy as np
import torch
from ase import units
from ase.constraints import FixCom
from ase.io import write
from ase.md.velocitydistribution import thermalize_momenta, Stationary
from ase.md.langevin import Langevin
from ase.geometry.rdf import get_rdf
from mace.calculators import mace_off

from run_water_md_challenge import build_water_box, compute_multi_origin_msd

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"


def main():
    t0 = time.perf_counter()
    run_name = "audit_eq4000_prod16000_gamma0001"
    seed = 999
    box_len = 9.865
    dt_fs = 0.5
    equil_steps = 4000   # 2.00 ps equilibration
    prod_steps = 16000   # 8.00 ps production
    sample_every = 20    # 10 fs per frame -> 800 frames
    friction_inv_fs = 0.001  # 10x weaker Langevin damping (tau = 1.0 ps)
    T_target = 300.0

    device = "cuda" if torch.cuda.is_available() else "cpu"
    calc = mace_off(model="small", device=device, default_dtype="float32")

    rng = np.random.default_rng(seed)
    water_box = build_water_box(box_len, rng)
    water_box.calc = calc
    thermalize_momenta(water_box, temperature_K=T_target, rng=rng)
    Stationary(water_box)
    water_box.set_constraint(FixCom())

    dyn = Langevin(
        water_box,
        timestep=dt_fs * units.fs,
        temperature_K=T_target,
        friction=friction_inv_fs / units.fs,
        fixcm=False,
        rng=rng,
    )

    print(f"=== Supplemental Audit MD: {run_name} (eq=2.0 ps, prod=8.0 ps, gamma=0.001 fs^-1) ===")
    dyn.run(equil_steps)
    print(f"Equilibration (2.00 ps) done in {time.perf_counter() - t0:.1f} s | T = {water_box.get_temperature():.1f} K")

    traj_frames = []
    prod_rows = []
    step_ctr = [0]

    def record():
        ep = float(water_box.get_potential_energy())
        ek = float(water_box.get_kinetic_energy())
        T = float(water_box.get_temperature())
        traj_frames.append(water_box.copy())
        prod_rows.append({
            "frame": len(traj_frames) - 1,
            "time_ps": round(step_ctr[0] * dt_fs * 1e-3, 4),
            "T_K": round(T, 3),
            "E_pot_eV": round(ep, 6),
            "E_kin_eV": round(ek, 6),
            "E_tot_eV": round(ep + ek, 6),
        })
        step_ctr[0] += sample_every

    dyn.attach(record, interval=sample_every)
    dyn.run(prod_steps)
    elapsed = time.perf_counter() - t0

    write(OUT_DIR / f"{run_name}.traj", traj_frames)
    with open(OUT_DIR / f"{run_name}_thermo.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["frame", "time_ps", "T_K", "E_pot_eV", "E_kin_eV", "E_tot_eV"])
        w.writeheader()
        w.writerows(prod_rows)

    t_arr = np.array([r["time_ps"] for r in prod_rows])
    T_arr = np.array([r["T_K"] for r in prod_rows])
    Ep_arr = np.array([r["E_pot_eV"] for r in prod_rows])
    ep_first_half = float(Ep_arr[t_arr < 4.0].mean())
    ep_second_half = float(Ep_arr[t_arr >= 4.0].mean())

    # RDF
    rmax, nbins = 4.80, 120
    rdf_list = []
    r_grid = None
    for f in traj_frames:
        g, r_grid = get_rdf(f, rmax=rmax, nbins=nbins, elements=(8, 8))
        rdf_list.append(g)
    g_oo = np.mean(rdf_list, axis=0)
    mask1 = (r_grid > 2.4) & (r_grid < 3.3)
    idx1 = int(np.argmax(g_oo[mask1]))
    r1 = float(r_grid[mask1][idx1])
    g1 = float(g_oo[mask1][idx1])
    rho_o = 32.0 / (box_len ** 3)
    dr = float(r_grid[1] - r_grid[0])
    n_oo_33 = float(4.0 * np.pi * rho_o * np.sum((r_grid[r_grid <= 3.30] ** 2) * g_oo[r_grid <= 3.30]) * dr)

    # Unwrapped O MSD
    o_idx = [i for i, s in enumerate(traj_frames[0].get_chemical_symbols()) if s == "O"]
    pos = np.array([f.get_positions()[o_idx] for f in traj_frames])
    diffs = np.diff(pos, axis=0)
    diffs -= box_len * np.round(diffs / box_len)
    unwrapped = np.concatenate([pos[0:1], pos[0:1] + np.cumsum(diffs, axis=0)], axis=0)

    dt_frame_ps = sample_every * dt_fs * 1e-3  # 0.01 ps
    max_lag = len(traj_frames) // 2  # 4.00 ps lag
    msd_mo = compute_multi_origin_msd(unwrapped, max_lag)
    t_mo = np.arange(max_lag + 1) * dt_frame_ps

    # Fit diffusive window [1.0, 4.0] ps and check log-log slope alpha
    fit_mask = (t_mo >= 1.0) & (t_mo <= 4.0)
    slope_mo, intercept_mo = np.polyfit(t_mo[fit_mask], msd_mo[fit_mask], 1)
    D_mo = float((slope_mo / 6.0) * 10.0)
    alpha = float(np.polyfit(np.log(t_mo[fit_mask]), np.log(msd_mo[fit_mask]), 1)[0])

    dD_yh = 0.740
    res = {
        "run_name": run_name,
        "seed": seed,
        "equil_ps": 2.0,
        "prod_ps": 8.0,
        "friction_inv_fs": friction_inv_fs,
        "elapsed_s": round(elapsed, 2),
        "T_mean_K": round(float(T_arr.mean()), 3),
        "T_std_K": round(float(T_arr.std()), 3),
        "E_pot_first4ps_eV": round(ep_first_half, 4),
        "E_pot_last4ps_eV": round(ep_second_half, 4),
        "E_pot_drift_eV": round(ep_second_half - ep_first_half, 4),
        "r1_A": round(r1, 4),
        "g1": round(g1, 4),
        "n_coord_OO_330A": round(n_oo_33, 3),
        "D_mo_1_to_4ps_1e-5_cm2_s": round(D_mo, 4),
        "D_mo_yh_est_1e-5_cm2_s": round(D_mo + dD_yh, 4),
        "diffusive_exponent_alpha_1_to_4ps": round(alpha, 3),
        "msd_at_4ps_A2": round(float(msd_mo[-1]), 4),
    }
    out_json = OUT_DIR / "water_md_audit_supplemental.json"
    out_json.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()

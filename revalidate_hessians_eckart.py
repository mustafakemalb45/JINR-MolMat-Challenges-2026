#!/usr/bin/env python3
"""
Independent Eckart-Projected Hessian Revalidation Across All 40 Species (Challenges 02-04)
==========================================================================================
Revalidates all 40 preserved optimized geometries in outputs/geometries_* using exact
analytical Eckart translational/rotational mass-weighted Hessian projection (hessian_eckart.py):
  - MACE (11 species)  : central finite-difference Cartesian Hessian (delta = 0.01 A)
  - MOPAC (11 species) : central finite-difference Cartesian Hessian (delta = 0.01 A)
  - GFN2-xTB (11 sp.)  : clean Cartesian Hessian from xtb 6.7.1 CLI (--gfn 2 --hess,
                         avoiding the xtb-python 22.1 coordinate-plane gradient asymmetry bug)
  - PySCF (7 species)  : exact analytical DFT Hessian (mf.Hessian().kernel()) + D3(BJ) Hessian
                         for Challenge 04b

Usage:
  python revalidate_hessians_eckart.py --backend mace
  python revalidate_hessians_eckart.py --backend qm
  python revalidate_hessians_eckart.py --backend merge
"""

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

os.environ.setdefault("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD", "1")

import numpy as np
from ase import units
from ase.io import read

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from hessian_eckart import analyze_hessian_eckart, finite_diff_cartesian_hessian


def run_mace_revalidation():
    import torch
    from mace.calculators import mace_mp, mace_off

    device = "cuda" if torch.cuda.is_available() else "cpu"
    calc_mp = mace_mp(model="medium", dispersion=True, default_dtype="float64", device=device)
    calc_off = mace_off(model="medium", default_dtype="float64", device=device)

    tasks = [
        ("Challenge_02", "MACE-MP-0+D3", "C2H6", "Challenge_02/outputs/geometries_mace/C2H6_mace_opt.xyz", calc_mp),
        ("Challenge_02", "MACE-MP-0+D3", "O2",   "Challenge_02/outputs/geometries_mace/O2_mace_opt.xyz",   calc_mp),
        ("Challenge_02", "MACE-MP-0+D3", "CO2",  "Challenge_02/outputs/geometries_mace/CO2_mace_opt.xyz",  calc_mp),
        ("Challenge_02", "MACE-MP-0+D3", "H2O",  "Challenge_02/outputs/geometries_mace/H2O_mace_opt.xyz",  calc_mp),
        ("Challenge_03", "MACE-OFF23",   "H2",   "Challenge_03/outputs/geometries_mace/H2_mace_opt.xyz",   calc_off),
        ("Challenge_03", "MACE-OFF23",   "C3H6", "Challenge_03/outputs/geometries_mace/C3H6_mace_opt.xyz", calc_off),
        ("Challenge_03", "MACE-OFF23",   "C3H8", "Challenge_03/outputs/geometries_mace/C3H8_mace_opt.xyz", calc_off),
        ("Challenge_04a", "MACE-OFF23",  "C4H6",     "Challenge_04/outputs/geometries_mace/C4H6_mace_opt.xyz",     calc_off),
        ("Challenge_04a", "MACE-OFF23",  "C3H3N",    "Challenge_04/outputs/geometries_mace/C3H3N_mace_opt.xyz",    calc_off),
        ("Challenge_04a", "MACE-OFF23",  "C7H9N_eq", "Challenge_04/outputs/geometries_mace/C7H9N_eq_mace_opt.xyz", calc_off),
        ("Challenge_04a", "MACE-OFF23",  "C7H9N_ax", "Challenge_04/outputs/geometries_mace/C7H9N_ax_mace_opt.xyz", calc_off),
    ]

    results = []
    for ch, meth, sp, rel_path, calc in tasks:
        atoms = read(ROOT / rel_path)
        H = finite_diff_cartesian_hessian(atoms, calc, delta=0.01)
        info = analyze_hessian_eckart(atoms, H)
        rec = {"challenge": ch, "method": meth, "species": sp, "hessian_source": "finite_diff_delta0.01A", "geometry_file": rel_path, **info}
        results.append(rec)
        print(f"[{ch:<13} | {meth:<13} | {sp:<9}] tr=({min(info['rigid_body_frequencies_cm1']):+6.1f},{max(info['rigid_body_frequencies_cm1']):+6.1f}) | low_int={info['lowest_internal_cm1']:+7.2f} | n_imag_all={info['n_imag_internal_all']} | n_imag_gen={info['n_imag_internal_genuine']}")
    return results


def parse_xtb_hessian(hess_path, n_atoms):
    """Parse xtb CLI Cartesian Hessian file ($hessian, Hartree/Bohr^2) -> [eV/A^2]."""
    n_dof = 3 * n_atoms
    vals = []
    for line in Path(hess_path).read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("$"):
            continue
        vals.extend(float(x) for x in s.split())
    H = np.array(vals[: n_dof * n_dof], dtype=float).reshape((n_dof, n_dof))
    # Convert Hartree/Bohr^2 -> eV/A^2
    return H * (units.Hartree / (units.Bohr ** 2))


def pyscf_analytical_hessian_ev_a2(atoms, xc, basis, spin=0, d3_method=None, grid_level=5, use_df=False):
    """Compute exact analytical DFT Hessian in PySCF + optional finite-diff D3(BJ) Hessian [eV/A^2]."""
    from pyscf import gto, dft

    atom_spec = [(s, tuple(p)) for s, p in zip(atoms.get_chemical_symbols(), atoms.get_positions())]
    mol = gto.M(atom=atom_spec, basis=basis, spin=spin, unit="Angstrom", verbose=0)
    mf = dft.UKS(mol) if spin > 0 else dft.RKS(mol)
    mf.xc = xc
    mf.grids.level = grid_level
    mf.conv_tol = 1e-10
    if use_df:
        mf = mf.density_fit()
    mf.kernel()
    # Exact analytical Hessian: shape (natm, natm, 3, 3) in Hartree / Bohr^2
    h_obj = mf.Hessian()
    h4 = h_obj.kernel()
    natm = len(atoms)
    H_ha_bohr2 = h4.transpose(0, 2, 1, 3).reshape(3 * natm, 3 * natm)
    H_ev_a2 = H_ha_bohr2 * (units.Hartree / (units.Bohr ** 2))

    if d3_method is not None:
        from dftd3.interface import DispersionModel, RationalDampingParam
        param = RationalDampingParam(method=d3_method)
        delta = 0.005  # Angstrom
        pos0 = atoms.get_positions().copy()
        nums = atoms.get_atomic_numbers()
        H_d3 = np.zeros((3 * natm, 3 * natm), dtype=float)
        for i in range(natm):
            for a_idx in range(3):
                col = 3 * i + a_idx
                p_p = pos0.copy(); p_p[i, a_idx] += delta
                g_p = DispersionModel(nums, p_p / units.Bohr).get_dispersion(param, grad=True)["gradient"].reshape(-1)
                p_m = pos0.copy(); p_m[i, a_idx] -= delta
                g_m = DispersionModel(nums, p_m / units.Bohr).get_dispersion(param, grad=True)["gradient"].reshape(-1)
                # g is dE/dR [Ha/Bohr]; d^2E/dR^2 [eV/A^2] = (g_p - g_m)/(2*delta_A) * (Ha/Bohr -> eV/A)
                H_d3[:, col] = ((g_p - g_m) / (2.0 * delta)) * (units.Hartree / units.Bohr)
        H_ev_a2 = H_ev_a2 + 0.5 * (H_d3 + H_d3.T)

    return 0.5 * (H_ev_a2 + H_ev_a2.T)


def run_qm_revalidation():
    from ase.calculators.mopac import MOPAC
    from pyscf import lib as pyscf_lib

    pyscf_lib.num_threads(min(16, os.cpu_count() or 8))
    null_dev = "NUL" if os.name == "nt" else "/dev/null"

    results = []
    # 1. MOPAC PM7 (11 species)
    mopac_tasks = [
        ("Challenge_02", "MOPAC PM7", "C2H6",     "Challenge_02/outputs/geometries_mopac/C2H6_mopac_pm7_opt.xyz", False),
        ("Challenge_02", "MOPAC PM7", "O2",       "Challenge_02/outputs/geometries_mopac/O2_mopac_pm7_opt.xyz",   True),
        ("Challenge_02", "MOPAC PM7", "CO2",      "Challenge_02/outputs/geometries_mopac/CO2_mopac_pm7_opt.xyz",  False),
        ("Challenge_02", "MOPAC PM7", "H2O",      "Challenge_02/outputs/geometries_mopac/H2O_mopac_pm7_opt.xyz",  False),
        ("Challenge_03", "MOPAC PM7", "H2",       "Challenge_03/outputs/geometries_mopac/H2_mopac_pm7_opt.xyz",   False),
        ("Challenge_03", "MOPAC PM7", "C3H6",     "Challenge_03/outputs/geometries_mopac/C3H6_mopac_pm7_opt.xyz", False),
        ("Challenge_03", "MOPAC PM7", "C3H8",     "Challenge_03/outputs/geometries_mopac/C3H8_mopac_pm7_opt.xyz", False),
        ("Challenge_04a", "MOPAC PM7", "C4H6",     "Challenge_04/outputs/geometries_mopac/C4H6_mopac_opt.xyz",     False),
        ("Challenge_04a", "MOPAC PM7", "C3H3N",    "Challenge_04/outputs/geometries_mopac/C3H3N_mopac_opt.xyz",    False),
        ("Challenge_04a", "MOPAC PM7", "C7H9N_eq", "Challenge_04/outputs/geometries_mopac/C7H9N_eq_mopac_opt.xyz", False),
        ("Challenge_04a", "MOPAC PM7", "C7H9N_ax", "Challenge_04/outputs/geometries_mopac/C7H9N_ax_mopac_opt.xyz", False),
    ]
    with tempfile.TemporaryDirectory() as tmpd:
        for ch, meth, sp, rel_path, is_trip in mopac_tasks:
            atoms = read(ROOT / rel_path)
            task_kw = "1SCF GRADIENTS TRIPLET UHF PRECISE" if is_trip else "1SCF GRADIENTS PRECISE"
            calc = MOPAC(method="PM7", task=task_kw, command=f"mopac PREFIX.mop > {null_dev} 2>&1", directory=tmpd, label=f"eck_{sp}")
            H = finite_diff_cartesian_hessian(atoms, calc, delta=0.01)
            info = analyze_hessian_eckart(atoms, H)
            rec = {"challenge": ch, "method": meth, "species": sp, "hessian_source": "finite_diff_delta0.01A", "geometry_file": rel_path, **info}
            results.append(rec)
            print(f"[{ch:<13} | {meth:<13} | {sp:<9}] tr=({min(info['rigid_body_frequencies_cm1']):+6.1f},{max(info['rigid_body_frequencies_cm1']):+6.1f}) | low_int={info['lowest_internal_cm1']:+7.2f} | n_imag_all={info['n_imag_internal_all']} | n_imag_gen={info['n_imag_internal_genuine']}")

    # 2. GFN2-xTB via xtb 6.7.1 CLI Cartesian Hessian (11 species)
    xtb_tasks = [
        ("Challenge_02", "GFN2-xTB", "C2H6",     "Challenge_02/outputs/geometries_xtb/C2H6_xtb_opt.xyz",     0),
        ("Challenge_02", "GFN2-xTB", "O2",       "Challenge_02/outputs/geometries_xtb/O2_xtb_opt.xyz",       2),
        ("Challenge_02", "GFN2-xTB", "CO2",      "Challenge_02/outputs/geometries_xtb/CO2_xtb_opt.xyz",      0),
        ("Challenge_02", "GFN2-xTB", "H2O",      "Challenge_02/outputs/geometries_xtb/H2O_xtb_opt.xyz",      0),
        ("Challenge_03", "GFN2-xTB", "H2",       "Challenge_03/outputs/geometries_xtb/H2_xtb_opt.xyz",       0),
        ("Challenge_03", "GFN2-xTB", "C3H6",     "Challenge_03/outputs/geometries_xtb/C3H6_xtb_opt.xyz",     0),
        ("Challenge_03", "GFN2-xTB", "C3H8",     "Challenge_03/outputs/geometries_xtb/C3H8_xtb_opt.xyz",     0),
        ("Challenge_04a", "GFN2-xTB", "C4H6",     "Challenge_04/outputs/geometries_xtb/C4H6_xtb_opt.xyz",     0),
        ("Challenge_04a", "GFN2-xTB", "C3H3N",    "Challenge_04/outputs/geometries_xtb/C3H3N_xtb_opt.xyz",    0),
        ("Challenge_04a", "GFN2-xTB", "C7H9N_eq", "Challenge_04/outputs/geometries_xtb/C7H9N_eq_xtb_opt.xyz", 0),
        ("Challenge_04a", "GFN2-xTB", "C7H9N_ax", "Challenge_04/outputs/geometries_xtb/C7H9N_ax_xtb_opt.xyz", 0),
    ]
    for ch, meth, sp, rel_path, uhf in xtb_tasks:
        xyz_path = ROOT / rel_path
        atoms = read(xyz_path)
        with tempfile.TemporaryDirectory() as td:
            cmd = ["xtb", str(xyz_path), "--gfn", "2", "--hess"] + (["--uhf", str(uhf)] if uhf else [])
            proc = subprocess.run(cmd, cwd=td, capture_output=True, text=True)
            if proc.returncode != 0:
                raise RuntimeError(f"xtb CLI failed on {sp}: {proc.stderr}")
            H = parse_xtb_hessian(Path(td) / "hessian", len(atoms))
        info = analyze_hessian_eckart(atoms, H)
        rec = {"challenge": ch, "method": meth, "species": sp, "hessian_source": "xtb_6.7.1_cli_hessian", "geometry_file": rel_path, **info}
        results.append(rec)
        print(f"[{ch:<13} | {meth:<13} | {sp:<9}] tr=({min(info['rigid_body_frequencies_cm1']):+6.1f},{max(info['rigid_body_frequencies_cm1']):+6.1f}) | low_int={info['lowest_internal_cm1']:+7.2f} | n_imag_all={info['n_imag_internal_all']} | n_imag_gen={info['n_imag_internal_genuine']}")

    # 3. PySCF analytical Hessian (7 species: Ch02 B3LYP/6-311++G** & Ch04b wB97X+D3(BJ)/def2-SVP)
    pyscf_tasks = [
        ("Challenge_02", "PySCF B3LYP",     "C2H6",  "Challenge_02/outputs/geometries_pyscf/C2H6_pyscf_b3lyp_opt.xyz", "b3lyp", "6-311++g**", 0, None, 5, False),
        ("Challenge_02", "PySCF B3LYP",     "O2",    "Challenge_02/outputs/geometries_pyscf/O2_pyscf_b3lyp_opt.xyz",   "b3lyp", "6-311++g**", 2, None, 5, False),
        ("Challenge_02", "PySCF B3LYP",     "CO2",   "Challenge_02/outputs/geometries_pyscf/CO2_pyscf_b3lyp_opt.xyz",  "b3lyp", "6-311++g**", 0, None, 5, False),
        ("Challenge_02", "PySCF B3LYP",     "H2O",   "Challenge_02/outputs/geometries_pyscf/H2O_pyscf_b3lyp_opt.xyz",  "b3lyp", "6-311++g**", 0, None, 5, False),
        ("Challenge_04b", "PySCF wB97X+D3", "C4H6",  "Challenge_04/outputs/geometries_pyscf_ex04/C4H6_pyscf_opt.xyz",  "wb97x", "def2-svp",   0, "wb97x", 4, True),
        ("Challenge_04b", "PySCF wB97X+D3", "C2H4",  "Challenge_04/outputs/geometries_pyscf_ex04/C2H4_pyscf_opt.xyz",  "wb97x", "def2-svp",   0, "wb97x", 4, True),
        ("Challenge_04b", "PySCF wB97X+D3", "C6H10", "Challenge_04/outputs/geometries_pyscf_ex04/C6H10_pyscf_opt.xyz", "wb97x", "def2-svp",   0, "wb97x", 4, True),
    ]
    for ch, meth, sp, rel_path, xc, basis, spin, d3m, gl, df in pyscf_tasks:
        atoms = read(ROOT / rel_path)
        H = pyscf_analytical_hessian_ev_a2(atoms, xc, basis, spin=spin, d3_method=d3m, grid_level=gl, use_df=df)
        info = analyze_hessian_eckart(atoms, H)
        h_src = "pyscf_analytical_hessian+d3_fd" if d3m else "pyscf_analytical_hessian"
        rec = {"challenge": ch, "method": meth, "species": sp, "hessian_source": h_src, "geometry_file": rel_path, **info}
        results.append(rec)
        print(f"[{ch:<13} | {meth:<13} | {sp:<9}] tr=({min(info['rigid_body_frequencies_cm1']):+6.1f},{max(info['rigid_body_frequencies_cm1']):+6.1f}) | low_int={info['lowest_internal_cm1']:+7.2f} | n_imag_all={info['n_imag_internal_all']} | n_imag_gen={info['n_imag_internal_genuine']}")

    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--backend", choices=["mace", "qm", "merge"], required=True)
    args = parser.parse_args()

    out_dir = ROOT / "Challenge_01" / "outputs"
    t0 = time.perf_counter()
    if args.backend == "mace":
        res = run_mace_revalidation()
        (out_dir / "eckart_hessian_revalidation_mace.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
        print(f"MACE revalidation ({len(res)} species) done in {time.perf_counter()-t0:.1f} s")
    elif args.backend == "qm":
        res = run_qm_revalidation()
        (out_dir / "eckart_hessian_revalidation_qm.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
        print(f"QM revalidation ({len(res)} species) done in {time.perf_counter()-t0:.1f} s")
    elif args.backend == "merge":
        mace_res = json.loads((out_dir / "eckart_hessian_revalidation_mace.json").read_text(encoding="utf-8"))
        qm_res = json.loads((out_dir / "eckart_hessian_revalidation_qm.json").read_text(encoding="utf-8"))
        all_res = mace_res + qm_res
        summary = {
            "total_species_audited": len(all_res),
            "n_genuine_imag_species_lt_minus10cm1": sum(1 for r in all_res if r["n_imag_internal_genuine"] > 0),
            "n_any_negative_internal_species": sum(1 for r in all_res if r["n_imag_internal_all"] > 0),
            "genuine_imag_entries": [
                {k: r[k] for k in ["challenge", "method", "species", "lowest_internal_cm1", "imag_internal_genuine_cm1", "rigid_body_frequencies_cm1"]}
                for r in all_res if r["n_imag_internal_genuine"] > 0
            ],
            "records": all_res,
        }
        out_path = ROOT / "eckart_hessian_revalidation_all40.json"
        out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(json.dumps({k: v for k, v in summary.items() if k != "records"}, indent=2))


if __name__ == "__main__":
    main()

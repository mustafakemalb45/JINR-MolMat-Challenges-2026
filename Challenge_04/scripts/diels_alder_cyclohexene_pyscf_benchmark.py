#!/usr/bin/env python3
"""
Challenge 04b — PySCF Functional & Dispersion Benchmark on Optimized Diels-Alder Geometries
===========================================================================================
Evaluates single-point def2-TZVP energies on the verified wB97X-D3(BJ)/def2-SVP geometries
(and adds the verified harmonic ZPE + thermal enthalpy correction dH_corr = +19.837 kJ/mol)
across:
  - wB97M-V / def2-TZVP (with exact VV10 nonlocal correlation — MACE-OFF23 reference family)
  - wB97X-V / def2-TZVP (with exact VV10 nonlocal correlation)
  - wB97X-D (XC) + D3(BJ) / def2-TZVP
  - wB97X (bare 2008) / def2-TZVP
  - wB97X + D3(BJ) / def2-TZVP (demonstrating medium-range dispersion double-counting)
  - B3LYP (bare) & B3LYP-D3(BJ) / def2-TZVP
  - PBE0-D3(BJ) / def2-TZVP
Saves structured results to ../outputs/diels_alder_cyclohexene_pyscf_benchmark.json.
"""

import json
import time
from pathlib import Path

import ase
import pyscf
from ase import units
from ase.io import read
from ase.units import kJ, mol
from pyscf import gto, dft, lib
import dftd3.pyscf as d3pyscf
from dftd3.interface import DispersionModel, RationalDampingParam

lib.num_threads(16)

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
GEOM_DIR = OUT_DIR / "geometries_pyscf_ex04"
EXPT_DRH_KJ = -166.70


def main():
    t0 = time.perf_counter()
    base_data = json.loads((OUT_DIR / "diels_alder_cyclohexene_pyscf.json").read_text(encoding="utf-8"))
    dZPE_kj = base_data["energetics"]["dZPE_kJ_mol"]
    dH_th_kj = base_data["energetics"]["dH_therm_kJ_mol"]
    dH_corr_kj = dZPE_kj + dH_th_kj  # +28.254 - 8.417 = +19.837 kJ/mol

    mols = {k: read(GEOM_DIR / f"{k}_pyscf_opt.xyz") for k in ("C4H6", "C2H4", "C6H10")}

    methods = [
        ("wB97M-V/def2-TZVP",        "wb97m_v",           "vv10", None),
        ("wB97M-D3(BJ)/def2-TZVP",   "HYB_MGGA_XC_WB97M_V", "",   "wb97m"),
        ("wB97X-V/def2-TZVP",        "wb97x_v",           "vv10", None),
        ("wB97X-D+D3(BJ)/def2-TZVP", "HYB_GGA_XC_WB97X_D", "",    "wb97x"),
        ("wB97X (bare)/def2-TZVP",   "wb97x",             "",     None),
        ("wB97X+D3(BJ)/def2-TZVP",   "wb97x",             "",     "d3pyscf"),
        ("B3LYP (bare)/def2-TZVP",   "b3lyp",             "",     None),
        ("B3LYP-D3(BJ)/def2-TZVP",   "b3lyp",             "",     "d3pyscf"),
        ("PBE0-D3(BJ)/def2-TZVP",    "pbe0",              "",     "d3pyscf"),
    ]

    print("=" * 80)
    print("  Challenge 04b: PySCF Functional & Dispersion Benchmark (def2-TZVP // def2-SVP)")
    print(f"  Using verified harmonic dZPE = {dZPE_kj:+.2f} kJ/mol, dH_therm = {dH_th_kj:+.2f} kJ/mol")
    print("=" * 80)

    results = []
    for label, xc, nlc, disp_mode in methods:
        E_ev = {}
        for sp, atoms in mols.items():
            m = gto.M(
                atom=[(s, tuple(p)) for s, p in zip(atoms.get_chemical_symbols(), atoms.positions)],
                basis="def2-tzvp",
                unit="Angstrom",
                charge=0,
                spin=0,
                verbose=0,
            )
            mf = dft.RKS(m, xc=xc).density_fit()
            mf.grids.level = 4
            mf.conv_tol = 1e-10
            if nlc:
                mf.nlc = nlc
                mf.nlcgrids.level = 2
            if disp_mode == "d3pyscf":
                mf = d3pyscf.energy(mf, version="d3bj")
            mf.kernel()
            if not mf.converged:
                raise RuntimeError(f"SCF failed for {label} on {sp}")
            e_ha = float(mf.e_tot)
            if disp_mode and disp_mode != "d3pyscf":
                p = RationalDampingParam(method=disp_mode)
                res = DispersionModel(atoms.get_atomic_numbers(), atoms.positions / units.Bohr).get_dispersion(p, grad=False)
                e_ha += float(res["energy"])
            E_ev[sp] = e_ha * units.Hartree

        dE_kj = (E_ev["C6H10"] - (E_ev["C4H6"] + E_ev["C2H4"])) / (kJ / mol)
        drH_kj = dE_kj + dH_corr_kj
        err_kj = drH_kj - EXPT_DRH_KJ
        rel_pct = 100.0 * err_kj / abs(EXPT_DRH_KJ)
        print(f"  {label:<26} | dE = {dE_kj:8.2f} | drH_298K = {drH_kj:8.2f} kJ/mol | err = {err_kj:+7.2f} kJ/mol ({rel_pct:+6.2f}%)")
        results.append({
            "label": label,
            "xc": xc,
            "nlc": nlc,
            "disp_mode": disp_mode,
            "E_C4H6_eV": E_ev["C4H6"],
            "E_C2H4_eV": E_ev["C2H4"],
            "E_C6H10_eV": E_ev["C6H10"],
            "dE_elec_kJ_mol": round(dE_kj, 3),
            "drH_298K_kJ_mol": round(drH_kj, 3),
            "abs_error_kJ_mol": round(err_kj, 3),
            "rel_error_pct": round(rel_pct, 2),
        })

    payload = {
        "challenge": "Challenge_04b_functional_benchmark",
        "pyscf_version": pyscf.__version__,
        "dZPE_kJ_mol": round(dZPE_kj, 3),
        "dH_therm_kJ_mol": round(dH_th_kj, 3),
        "expt_ref_kJ_mol": EXPT_DRH_KJ,
        "methods": results,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_file = OUT_DIR / "diels_alder_cyclohexene_pyscf_benchmark.json"
    out_file.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved benchmark to: {out_file} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

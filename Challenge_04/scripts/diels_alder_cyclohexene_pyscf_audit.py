#!/usr/bin/env python3
"""
Challenge 04b — Rigorous PySCF Functional, LibXC, Dispersion & Basis-Set Audit
===============================================================================
1. Prints exact LibXC IDs, VV10 nlc_coeff, and simple-dftd3 damping parameters.
2. Computes TRUE wB97M-D3(BJ) (HYB_MGGA_XC_WB97M_V with VV10 explicitly disabled,
   verifying E_nlc == 0.0, plus D3(BJ) with method='wb97m') and TRUE wB97X-D3(BJ)
   (HYB_GGA_XC_WB97X_V with VV10 disabled + D3(BJ) with method='wb97x') alongside
   wB97M-V (native VV10), wB97X-V (native VV10), wB97X (bare 2008 & +D3(BJ)),
   B3LYP (bare & +D3(BJ)), and PBE0+D3(BJ) at def2-TZVP.
3. Quantifies Basis-Set Convergence (BSIE: def2-SVP -> def2-TZVP -> def2-QZVP)
   and Boys-Bernardi fragment Counterpoise BSSE estimate at def2-SVP and def2-TZVP.
"""

import json
import time
from pathlib import Path

import numpy as np
import pyscf
from ase import units
from ase.io import read
from ase.units import kJ, mol
from pyscf import gto, dft, lib
from pyscf.dft import libxc
import dftd3.pyscf as d3pyscf
from dftd3.interface import DispersionModel, RationalDampingParam

lib.num_threads(16)

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
GEOM_DIR = OUT_DIR / "geometries_pyscf_ex04"
EXPT_DRH_KJ = -166.70


def atoms_to_pyscf(atoms):
    return [(s, tuple(p)) for s, p in zip(atoms.get_chemical_symbols(), atoms.positions)]


def eval_dft(atoms, xc, basis, disable_nlc=False, d3_method=None, grid_level=4):
    m = gto.M(atom=atoms_to_pyscf(atoms), basis=basis, unit="Angstrom", charge=0, spin=0, verbose=0)
    mf = dft.RKS(m, xc=xc).density_fit()
    mf.grids.level = grid_level
    mf.conv_tol = 1e-10
    if disable_nlc:
        mf.nlc = ""
        mf.do_nlc = lambda *args, **kwargs: False
    elif mf.do_nlc():
        mf.nlcgrids.level = 2
    mf.kernel()
    if not mf.converged:
        raise RuntimeError(f"SCF failed for {xc}/{basis}")
    e_scf = float(mf.e_tot)
    e_nlc = float(mf.scf_summary.get("nlc", 0.0))
    if disable_nlc:
        assert abs(e_nlc) < 1e-12, f"VV10 was NOT disabled! e_nlc={e_nlc}"
    e_d3 = 0.0
    if d3_method:
        p = RationalDampingParam(method=d3_method)
        res = DispersionModel(atoms.get_atomic_numbers(), atoms.positions / units.Bohr).get_dispersion(p, grad=False)
        e_d3 = float(res["energy"])
    return {
        "e_tot_Ha": e_scf + e_d3,
        "e_scf_Ha": e_scf,
        "e_nlc_Ha": e_nlc,
        "e_d3_Ha": e_d3,
        "do_nlc": bool(mf.do_nlc()),
    }


def boys_bernardi_adduct_bsse(c6h10_atoms, xc, basis, grid_level=4):
    """
    Estimate fragment-level Boys-Bernardi BSSE at the cyclohexene adduct geometry by
    partitioning C6H10 into the C4H6 diene moiety (C1,C2,C3,C6 + their 6 H) and the
    C2H4 dienophile moiety (C4,C5 + their 4 H). Note: because the two moieties are
    covalently bonded in the adduct, each isolated closed-shell fragment is a diradical
    at the adduct geometry; therefore we compute the single-point ghost-basis lowering
    of each neutral fragment in triplet/singlet-UKS or restricted-open-shell reference
    ONLY to measure basis-function borrowing (BSSE) at the frozen fragment geometry:
      BSSE(frag) = E(frag + ghost_partner) - E(frag_alone)
    Specifically, we use UKS (spin=2, triplet diradical corresponding to the two
    homolytically cleaved sigma bonds) with identical spin state with/without ghosts.
    """
    # In build_species / C6H10_pyscf_opt.xyz:
    # C0=C1 (double bond), C2, C5 allylic carbons, C3-C4 newly formed back C-C (from ethene)
    # Wait: verify C-C connectivity programmatically to assign H atoms unambiguously.
    pos = c6h10_atoms.positions
    syms = c6h10_atoms.get_chemical_symbols()
    c4_core = {0, 1, 2, 5}
    c2_core = {3, 4}
    frag_a_idx = set(c4_core)
    frag_b_idx = set(c2_core)
    for i, s in enumerate(syms):
        if s == "H":
            dists_c = [(np.linalg.norm(pos[i] - pos[c]), c) for c in range(6)]
            nearest_c = min(dists_c)[1]
            if nearest_c in c4_core:
                frag_a_idx.add(i)
            else:
                frag_b_idx.add(i)
    frag_a_idx = sorted(frag_a_idx)
    frag_b_idx = sorted(frag_b_idx)
    assert len(frag_a_idx) == 10 and len(frag_b_idx) == 6

    def calc_frag(real_idx, ghost_idx):
        atom_list = [(syms[i], tuple(pos[i])) for i in real_idx]
        atom_list += [(f"X-{syms[i]}", tuple(pos[i])) for i in ghost_idx]
        basis_dict = {s: basis for s in ("C", "H")}
        for s in ("C", "H"):
            basis_dict[f"X-{s}"] = gto.basis.load(basis, s)
        m = gto.M(atom=atom_list, basis=basis_dict, unit="Angstrom", charge=0, spin=2, verbose=0)
        mf = dft.UKS(m, xc=xc).density_fit()
        mf.nlc = ""
        mf.do_nlc = lambda *args, **kwargs: False
        mf.grids.level = grid_level
        mf.conv_tol = 1e-9
        mf.max_cycle = 200
        mf.kernel()
        if not mf.converged:
            mf = mf.newton()
            mf.kernel()
        return float(mf.e_tot)

    ea_no = calc_frag(frag_a_idx, [])
    ea_gh = calc_frag(frag_a_idx, frag_b_idx)
    eb_no = calc_frag(frag_b_idx, [])
    eb_gh = calc_frag(frag_b_idx, frag_a_idx)
    bsse_a_kj = (ea_gh - ea_no) * units.Hartree / (kJ / mol)
    bsse_b_kj = (eb_gh - eb_no) * units.Hartree / (kJ / mol)
    return {
        "bsse_C4H6_moiety_kJ_mol": round(bsse_a_kj, 3),
        "bsse_C2H4_moiety_kJ_mol": round(bsse_b_kj, 3),
        "bsse_total_kJ_mol": round(bsse_a_kj + bsse_b_kj, 3),
    }


def main():
    t0 = time.perf_counter()
    base_data = json.loads((OUT_DIR / "diels_alder_cyclohexene_pyscf.json").read_text(encoding="utf-8"))
    dZPE_kj = base_data["energetics"]["dZPE_kJ_mol"]
    dH_th_kj = base_data["energetics"]["dH_therm_kJ_mol"]
    dH_corr_kj = dZPE_kj + dH_th_kj

    mols = {k: read(GEOM_DIR / f"{k}_pyscf_opt.xyz") for k in ("C4H6", "C2H4", "C6H10")}

    print("=" * 84)
    print("  Challenge 04b Audit: LibXC IDs, True wB97M-D3(BJ) (VV10=OFF), QZVP BSIE & BSSE")
    print("=" * 84)

    # 1. Record exact LibXC metadata and D3(BJ) damping parameters
    xc_meta = {}
    for xc_name in ["b3lyp", "pbe0", "wb97x", "HYB_GGA_XC_WB97X_D", "wb97x_v", "wb97m_v"]:
        parsed = libxc.parse_xc(xc_name)
        xc_meta[xc_name] = {
            "libxc_parsed": str(parsed),
            "nlc_coeff": str(libxc.nlc_coeff(xc_name)),
            "hybrid_coeff": str(libxc.hybrid_coeff(xc_name)),
            "rsh_coeff": str(libxc.rsh_coeff(xc_name)),
        }
        print(f"  LibXC [{xc_name:<18}]: rsh={xc_meta[xc_name]['rsh_coeff']} | nlc={xc_meta[xc_name]['nlc_coeff']}")

    # Inspect simple-dftd3 parameters directly
    d3_params = {}
    for fn in ["wb97m", "wb97x", "b3lyp", "pbe0"]:
        p = RationalDampingParam(method=fn)
        d3_params[fn] = repr(p)
        print(f"  simple-dftd3 [{fn:<6}]: {repr(p)}")

    # 2. Functional table at def2-TZVP (strictly separating VV10 vs D3(BJ))
    specs = [
        ("wB97M-V/def2-TZVP (VV10)",            "wb97m_v",           False, None),
        ("wB97M-D3(BJ)/def2-TZVP (VV10=OFF)",   "wb97m_v",           True,  "wb97m"),
        ("wB97M (no disp)/def2-TZVP",           "wb97m_v",           True,  None),
        ("wB97X-V/def2-TZVP (VV10)",            "wb97x_v",           False, None),
        ("wB97X-D3(BJ)/def2-TZVP (XC=wB97X-V)", "wb97x_v",           True,  "wb97x"),
        ("wB97X (2008 bare)/def2-TZVP",         "wb97x",             True,  None),
        ("wB97X (2008)+D3(BJ)/def2-TZVP",       "wb97x",             True,  "wb97x"),
        ("B3LYP (bare)/def2-TZVP",              "b3lyp",             True,  None),
        ("B3LYP-D3(BJ)/def2-TZVP",              "b3lyp",             True,  "b3lyp"),
        ("PBE0-D3(BJ)/def2-TZVP",               "pbe0",              True,  "pbe0"),
    ]

    print("\n--- Clean def2-TZVP Functional & Dispersion Matrix (Zero VV10+D3 Double-Counting) ---")
    func_rows = []
    for label, xc, disable_nlc, d3m in specs:
        res = {sp: eval_dft(atoms, xc, "def2-tzvp", disable_nlc=disable_nlc, d3_method=d3m) for sp, atoms in mols.items()}
        dE_kj = (res["C6H10"]["e_tot_Ha"] - res["C4H6"]["e_tot_Ha"] - res["C2H4"]["e_tot_Ha"]) * units.Hartree / (kJ / mol)
        dE_nlc_kj = (res["C6H10"]["e_nlc_Ha"] - res["C4H6"]["e_nlc_Ha"] - res["C2H4"]["e_nlc_Ha"]) * units.Hartree / (kJ / mol)
        dE_d3_kj = (res["C6H10"]["e_d3_Ha"] - res["C4H6"]["e_d3_Ha"] - res["C2H4"]["e_d3_Ha"]) * units.Hartree / (kJ / mol)
        drH_kj = dE_kj + dH_corr_kj
        err_kj = drH_kj - EXPT_DRH_KJ
        print(
            f"  {label:<38} | dE={dE_kj:8.2f} | dE_nlc={dE_nlc_kj:+6.2f} | dE_D3={dE_d3_kj:+6.2f} | "
            f"drH_298={drH_kj:8.2f} kJ/mol | err={err_kj:+7.2f} ({100*err_kj/abs(EXPT_DRH_KJ):+5.1f}%)"
        )
        func_rows.append({
            "label": label,
            "xc": xc,
            "vv10_enabled": not disable_nlc,
            "d3_method": d3m,
            "dE_elec_kJ_mol": round(dE_kj, 3),
            "dE_nlc_kJ_mol": round(dE_nlc_kj, 3),
            "dE_d3_kJ_mol": round(dE_d3_kj, 3),
            "drH_298K_kJ_mol": round(drH_kj, 3),
            "abs_error_kJ_mol": round(err_kj, 3),
            "rel_error_pct": round(100.0 * err_kj / abs(EXPT_DRH_KJ), 2),
        })

    # 3. Basis-set ladder (def2-SVP -> def2-TZVP -> def2-QZVP) using true wB97M-D3(BJ) (VV10=OFF) and wB97X+D3(BJ)
    print("\n--- Basis-Set Convergence Ladder (def2-SVP -> def2-TZVP -> def2-QZVP) ---")
    basis_ladder = {}
    for tag, xc, d3m in [("wB97M-D3(BJ)", "wb97m_v", "wb97m"), ("wB97X_2008+D3(BJ)", "wb97x", "wb97x")]:
        basis_ladder[tag] = {}
        for bas in ["def2-svp", "def2-tzvp", "def2-qzvp"]:
            res = {sp: eval_dft(atoms, xc, bas, disable_nlc=True, d3_method=d3m) for sp, atoms in mols.items()}
            dE_kj = (res["C6H10"]["e_tot_Ha"] - res["C4H6"]["e_tot_Ha"] - res["C2H4"]["e_tot_Ha"]) * units.Hartree / (kJ / mol)
            drH_kj = dE_kj + dH_corr_kj
            basis_ladder[tag][bas] = {"dE_elec_kJ_mol": round(dE_kj, 3), "drH_298K_kJ_mol": round(drH_kj, 3)}
            print(f"  {tag:<18} / {bas:<10}: dE = {dE_kj:8.2f} kJ/mol | drH_298K = {drH_kj:8.2f} kJ/mol")

    # 4. Quantitative fragment Boys-Bernardi BSSE check at def2-SVP and def2-TZVP (for wB97X bare XC)
    print("\n--- Quantitative Fragment Boys-Bernardi BSSE Estimate (Adduct Geometry, UKS Triplet Fragments) ---")
    bsse = {}
    for bas in ["def2-svp", "def2-tzvp"]:
        bsse[bas] = boys_bernardi_adduct_bsse(mols["C6H10"], "wb97x", bas, grid_level=4)
        print(f"  BSSE ({bas:<9}): C4H6_moiety={bsse[bas]['bsse_C4H6_moiety_kJ_mol']:+.2f}, C2H4_moiety={bsse[bas]['bsse_C2H4_moiety_kJ_mol']:+.2f}, Total={bsse[bas]['bsse_total_kJ_mol']:+.2f} kJ/mol")

    svp_to_tzvp = basis_ladder["wB97X_2008+D3(BJ)"]["def2-tzvp"]["dE_elec_kJ_mol"] - basis_ladder["wB97X_2008+D3(BJ)"]["def2-svp"]["dE_elec_kJ_mol"]
    tzvp_to_qzvp = basis_ladder["wB97X_2008+D3(BJ)"]["def2-qzvp"]["dE_elec_kJ_mol"] - basis_ladder["wB97X_2008+D3(BJ)"]["def2-tzvp"]["dE_elec_kJ_mol"]
    delta_bsse = bsse["def2-tzvp"]["bsse_total_kJ_mol"] - bsse["def2-svp"]["bsse_total_kJ_mol"]
    print(f"\n  SVP->TZVP total shift = {svp_to_tzvp:+.2f} kJ/mol | Fragment BSSE reduction (SVP->TZVP) = {delta_bsse:+.2f} kJ/mol | Remaining intrinsic BSIE = {svp_to_tzvp - delta_bsse:+.2f} kJ/mol")
    print(f"  TZVP->QZVP residual shift = {tzvp_to_qzvp:+.2f} kJ/mol")

    payload = {
        "challenge": "Challenge_04b_scientific_audit",
        "pyscf_version": pyscf.__version__,
        "libxc_metadata": xc_meta,
        "simple_dftd3_params": d3_params,
        "dZPE_kJ_mol": round(dZPE_kj, 3),
        "dH_therm_kJ_mol": round(dH_th_kj, 3),
        "expt_ref_kJ_mol": EXPT_DRH_KJ,
        "functional_matrix_def2_tzvp": func_rows,
        "basis_set_ladder": basis_ladder,
        "fragment_bsse_estimate": bsse,
        "svp_to_tzvp_decomposition": {
            "total_shift_kJ_mol": round(svp_to_tzvp, 3),
            "fragment_bsse_reduction_kJ_mol": round(delta_bsse, 3),
            "intrinsic_bsie_estimate_kJ_mol": round(svp_to_tzvp - delta_bsse, 3),
            "tzvp_to_qzvp_residual_kJ_mol": round(tzvp_to_qzvp, 3),
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_file = OUT_DIR / "diels_alder_cyclohexene_pyscf_audit.json"
    out_file.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved audit JSON to: {out_file} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

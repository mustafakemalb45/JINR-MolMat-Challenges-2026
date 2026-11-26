#!/usr/bin/env python3
"""
Recalculate GFN2-xTB ZPE and 298.15 K Thermal Corrections from Validated Eckart Frequencies
===========================================================================================
Reads the ALREADY-COMPUTED electronic energies from the preserved original JSON outputs
and the validated xtb 6.7.1 CLI Eckart-projected harmonic frequencies from
`eckart_hessian_revalidation_all40.json`, without repeating geometry optimizations or MD.

Preserves all original JSON outputs untouched and writes a dedicated comparison record to:
  xtb_cli_eckart_thermochemistry_corrections.json
"""

import json
from pathlib import Path
import numpy as np
from ase.io import read
from ase.thermochemistry import IdealGasThermo
from ase.units import kJ, mol, kcal, invcm, kB

ROOT = Path(__file__).resolve().parent


def to_kj(ev):
    return float(ev / (kJ / mol))


def to_kcal(ev):
    return float(ev / (kcal / mol))


def calc_species_thermo(atoms, e_elec_ev, internal_cm1, geometry, symmetrynumber, spin=0):
    vib_e = [f * invcm for f in internal_cm1 if f > 0.0]
    zpe = 0.5 * float(np.sum(vib_e))
    thermo = IdealGasThermo(
        vib_energies=vib_e,
        potentialenergy=e_elec_ev,
        atoms=atoms,
        geometry=geometry,
        symmetrynumber=symmetrynumber,
        spin=spin,
    )
    h_298 = float(thermo.get_enthalpy(temperature=298.15, verbose=False))
    g_298 = float(thermo.get_gibbs_energy(temperature=298.15, pressure=101325.0, verbose=False))
    return {
        "E_elec_eV": e_elec_ev,
        "ZPE_eV": zpe,
        "H_thermal_eV": h_298 - (e_elec_ev + zpe),
        "H_298K_eV": h_298,
        "G_298K_eV": g_298,
        "lowest_internal_cm1": float(internal_cm1[0]),
        "n_internal_modes": len(internal_cm1),
    }


def main():
    eck = json.loads((ROOT / "eckart_hessian_revalidation_all40.json").read_text(encoding="utf-8"))
    eck_map = {
        (r["challenge"], r["species"]): r
        for r in eck["records"]
        if r["method"] == "GFN2-xTB"
    }

    # --- Challenge 02: Ethane Combustion ---
    ch02_orig = json.loads((ROOT / "Challenge_02/outputs/ethane_combustion_xtb.json").read_text(encoding="utf-8"))
    ch02_specs = {"C2H6": ("nonlinear", 6, 0), "O2": ("linear", 2, 1), "CO2": ("linear", 2, 0), "H2O": ("nonlinear", 2, 0)}
    ch02_corr = {}
    for sp, (geom, sym, spin) in ch02_specs.items():
        r_eck = eck_map[("Challenge_02", sp)]
        atoms = read(ROOT / r_eck["geometry_file"])
        e_elec = ch02_orig["species"][sp]["E_elec_eV"]
        ch02_corr[sp] = calc_species_thermo(atoms, e_elec, r_eck["internal_projected_frequencies_cm1"], geom, sym, spin=spin)
        ch02_corr[sp]["orig_ZPE_eV"] = ch02_orig["species"][sp]["ZPE_eV"]
        ch02_corr[sp]["dZPE_corr_minus_orig_kJ_mol"] = round(to_kj(ch02_corr[sp]["ZPE_eV"] - ch02_orig["species"][sp]["ZPE_eV"]), 4)

    dE_02 = (2*ch02_corr["CO2"]["E_elec_eV"] + 3*ch02_corr["H2O"]["E_elec_eV"]) - (ch02_corr["C2H6"]["E_elec_eV"] + 3.5*ch02_corr["O2"]["E_elec_eV"])
    dZPE_02 = (2*ch02_corr["CO2"]["ZPE_eV"] + 3*ch02_corr["H2O"]["ZPE_eV"]) - (ch02_corr["C2H6"]["ZPE_eV"] + 3.5*ch02_corr["O2"]["ZPE_eV"])
    dH_02 = (2*ch02_corr["CO2"]["H_298K_eV"] + 3*ch02_corr["H2O"]["H_298K_eV"]) - (ch02_corr["C2H6"]["H_298K_eV"] + 3.5*ch02_corr["O2"]["H_298K_eV"])
    dH_th_02 = dH_02 - (dE_02 + dZPE_02)
    expt_02 = -1428.70
    ch02_orig_kj = ch02_orig["energetics"]["dcH_298K_kJ_mol"]
    ch02_corr_kj = to_kj(dH_02)

    # --- Challenge 03: Propene Hydrogenation ---
    ch03_orig = json.loads((ROOT / "Challenge_03/outputs/propene_hydrogenation_xtb.json").read_text(encoding="utf-8"))
    ch03_specs = {"H2": ("linear", 2, 0), "C3H6": ("nonlinear", 1, 0), "C3H8": ("nonlinear", 2, 0)}
    ch03_corr = {}
    for sp, (geom, sym, spin) in ch03_specs.items():
        r_eck = eck_map[("Challenge_03", sp)]
        atoms = read(ROOT / r_eck["geometry_file"])
        e_elec = ch03_orig["species"][sp]["E_elec_eV"]
        ch03_corr[sp] = calc_species_thermo(atoms, e_elec, r_eck["internal_projected_frequencies_cm1"], geom, sym, spin=spin)
        ch03_corr[sp]["orig_ZPE_eV"] = ch03_orig["species"][sp]["ZPE_eV"]
        ch03_corr[sp]["dZPE_corr_minus_orig_kJ_mol"] = round(to_kj(ch03_corr[sp]["ZPE_eV"] - ch03_orig["species"][sp]["ZPE_eV"]), 4)

    dE_03 = ch03_corr["C3H8"]["E_elec_eV"] - (ch03_corr["C3H6"]["E_elec_eV"] + ch03_corr["H2"]["E_elec_eV"])
    dZPE_03 = ch03_corr["C3H8"]["ZPE_eV"] - (ch03_corr["C3H6"]["ZPE_eV"] + ch03_corr["H2"]["ZPE_eV"])
    dH_03 = ch03_corr["C3H8"]["H_298K_eV"] - (ch03_corr["C3H6"]["H_298K_eV"] + ch03_corr["H2"]["H_298K_eV"])
    dH_th_03 = dH_03 - (dE_03 + dZPE_03)
    expt_03 = -125.11
    ch03_orig_kj = ch03_orig["energetics"]["dH_298K_kJ_mol"]
    ch03_corr_kj = to_kj(dH_03)

    # --- Challenge 04a: Diels-Alder Acrylonitrile ---
    ch04_orig = json.loads((ROOT / "Challenge_04/outputs/diels_alder_acrylonitrile_xtb.json").read_text(encoding="utf-8"))
    ch04_specs = {"C4H6": ("nonlinear", 2, 0), "C3H3N": ("nonlinear", 1, 0), "C7H9N_eq": ("nonlinear", 1, 0), "C7H9N_ax": ("nonlinear", 1, 0)}
    ch04_corr = {}
    for sp, (geom, sym, spin) in ch04_specs.items():
        r_eck = eck_map[("Challenge_04a", sp)]
        atoms = read(ROOT / r_eck["geometry_file"])
        e_elec = ch04_orig["species"][sp]["E_elec_eV"]
        ch04_corr[sp] = calc_species_thermo(atoms, e_elec, r_eck["internal_projected_frequencies_cm1"], geom, sym, spin=spin)
        ch04_corr[sp]["orig_ZPE_eV"] = ch04_orig["species"][sp]["ZPE_eV"]
        ch04_corr[sp]["dZPE_corr_minus_orig_kJ_mol"] = round(to_kj(ch04_corr[sp]["ZPE_eV"] - ch04_orig["species"][sp]["ZPE_eV"]), 4)

    dG_ax_eq = ch04_corr["C7H9N_ax"]["G_298K_eV"] - ch04_corr["C7H9N_eq"]["G_298K_eV"]
    dH_ax_eq = ch04_corr["C7H9N_ax"]["H_298K_eV"] - ch04_corr["C7H9N_eq"]["H_298K_eV"]
    w_ax = float(np.exp(-dG_ax_eq / (kB * 298.15)))
    p_eq, p_ax = 1.0 / (1.0 + w_ax), w_ax / (1.0 + w_ax)
    h_prod_boltz = p_eq * ch04_corr["C7H9N_eq"]["H_298K_eV"] + p_ax * ch04_corr["C7H9N_ax"]["H_298K_eV"]

    dE_04 = ch04_corr["C7H9N_eq"]["E_elec_eV"] - (ch04_corr["C4H6"]["E_elec_eV"] + ch04_corr["C3H3N"]["E_elec_eV"])
    dZPE_04 = ch04_corr["C7H9N_eq"]["ZPE_eV"] - (ch04_corr["C4H6"]["ZPE_eV"] + ch04_corr["C3H3N"]["ZPE_eV"])
    dH_04 = ch04_corr["C7H9N_eq"]["H_298K_eV"] - (ch04_corr["C4H6"]["H_298K_eV"] + ch04_corr["C3H3N"]["H_298K_eV"])
    dH_th_04 = dH_04 - (dE_04 + dZPE_04)
    dH_04_boltz = h_prod_boltz - (ch04_corr["C4H6"]["H_298K_eV"] + ch04_corr["C3H3N"]["H_298K_eV"])
    expt_04 = -170.10
    ch04_orig_kj = ch04_orig["energetics"]["drH_298K_kJ_mol"]
    ch04_corr_kj = to_kj(dH_04)
    ch04_orig_boltz_kj = ch04_orig["energetics"]["drH_298K_boltz_kJ_mol"]
    ch04_corr_boltz_kj = to_kj(dH_04_boltz)

    out = {
        "description": (
            "GFN2-xTB ZPE and 298.15 K thermal enthalpy corrections recalculated from validated "
            "xtb 6.7.1 CLI Eckart-projected frequencies (eckart_hessian_revalidation_all40.json) "
            "using preserved electronic energies, without rerunning geometry optimizations. "
            "Original xtb-python 22.1 outputs are preserved unmodified."
        ),
        "Challenge_02_ethane_combustion": {
            "species": ch02_corr,
            "original_xtb_python_22_1": {
                "dE_elec_kJ_mol": round(ch02_orig["energetics"]["dE_elec_kJ_mol"], 3),
                "dZPE_kJ_mol": round(ch02_orig["energetics"]["dZPE_kJ_mol"], 3),
                "dH_therm_kJ_mol": round(ch02_orig["energetics"]["dH_therm_kJ_mol"], 3),
                "dcH_298K_kJ_mol": round(ch02_orig_kj, 3),
                "rel_error_pct": round(100.0 * (ch02_orig_kj - expt_02) / abs(expt_02), 2),
            },
            "corrected_xtb_cli_eckart": {
                "dE_elec_kJ_mol": round(to_kj(dE_02), 3),
                "dZPE_kJ_mol": round(to_kj(dZPE_02), 3),
                "dE_0K_kJ_mol": round(to_kj(dE_02 + dZPE_02), 3),
                "dH_therm_kJ_mol": round(to_kj(dH_th_02), 3),
                "dcH_298K_eV": round(dH_02, 6),
                "dcH_298K_kJ_mol": round(ch02_corr_kj, 3),
                "dcH_298K_kcal_mol": round(to_kcal(dH_02), 3),
                "abs_error_kJ_mol": round(ch02_corr_kj - expt_02, 3),
                "rel_error_pct": round(100.0 * (ch02_corr_kj - expt_02) / abs(expt_02), 2),
            },
            "delta_corrected_minus_original_kJ_mol": round(ch02_corr_kj - ch02_orig_kj, 3),
        },
        "Challenge_03_propene_hydrogenation": {
            "species": ch03_corr,
            "original_xtb_python_22_1": {
                "dE_elec_kJ_mol": round(ch03_orig["energetics"]["dE_elec_kJ_mol"], 3),
                "dZPE_kJ_mol": round(ch03_orig["energetics"]["dZPE_kJ_mol"], 3),
                "dH_therm_kJ_mol": round(ch03_orig["energetics"]["dH_therm_kJ_mol"], 3),
                "dH_298K_kJ_mol": round(ch03_orig_kj, 3),
                "rel_error_pct": round(100.0 * (ch03_orig_kj - expt_03) / abs(expt_03), 2),
            },
            "corrected_xtb_cli_eckart": {
                "dE_elec_kJ_mol": round(to_kj(dE_03), 3),
                "dZPE_kJ_mol": round(to_kj(dZPE_03), 3),
                "dE_0K_kJ_mol": round(to_kj(dE_03 + dZPE_03), 3),
                "dH_therm_kJ_mol": round(to_kj(dH_th_03), 3),
                "dH_298K_eV": round(dH_03, 6),
                "dH_298K_kJ_mol": round(ch03_corr_kj, 3),
                "dH_298K_kcal_mol": round(to_kcal(dH_03), 3),
                "abs_error_kJ_mol": round(ch03_corr_kj - expt_03, 3),
                "rel_error_pct": round(100.0 * (ch03_corr_kj - expt_03) / abs(expt_03), 2),
            },
            "delta_corrected_minus_original_kJ_mol": round(ch03_corr_kj - ch03_orig_kj, 3),
        },
        "Challenge_04a_diels_alder_acrylonitrile": {
            "species": ch04_corr,
            "conformer_analysis_corrected": {
                "dH_ax_minus_eq_kJ_mol": round(to_kj(dH_ax_eq), 3),
                "dG_ax_minus_eq_kJ_mol": round(to_kj(dG_ax_eq), 3),
                "boltzmann_weight_eq": round(p_eq, 4),
                "boltzmann_weight_ax": round(p_ax, 4),
            },
            "original_xtb_python_22_1": {
                "dE_elec_kJ_mol": round(ch04_orig["energetics"]["dE_elec_kJ_mol"], 3),
                "dZPE_kJ_mol": round(ch04_orig["energetics"]["dZPE_kJ_mol"], 3),
                "dH_therm_kJ_mol": round(ch04_orig["energetics"]["dH_therm_kJ_mol"], 3),
                "drH_298K_eq_kJ_mol": round(ch04_orig_kj, 3),
                "drH_298K_boltzmann_kJ_mol": round(ch04_orig_boltz_kj, 3),
                "rel_error_pct": round(100.0 * (ch04_orig_kj - expt_04) / abs(expt_04), 2),
            },
            "corrected_xtb_cli_eckart": {
                "dE_elec_kJ_mol": round(to_kj(dE_04), 3),
                "dZPE_kJ_mol": round(to_kj(dZPE_04), 3),
                "dE_0K_kJ_mol": round(to_kj(dE_04 + dZPE_04), 3),
                "dH_therm_kJ_mol": round(to_kj(dH_th_04), 3),
                "drH_298K_eq_eV": round(dH_04, 6),
                "drH_298K_eq_kJ_mol": round(ch04_corr_kj, 3),
                "drH_298K_boltzmann_kJ_mol": round(ch04_corr_boltz_kj, 3),
                "abs_error_eq_kJ_mol": round(ch04_corr_kj - expt_04, 3),
                "rel_error_eq_pct": round(100.0 * (ch04_corr_kj - expt_04) / abs(expt_04), 2),
            },
            "delta_corrected_minus_original_eq_kJ_mol": round(ch04_corr_kj - ch04_orig_kj, 3),
            "delta_corrected_minus_original_boltz_kJ_mol": round(ch04_corr_boltz_kj - ch04_orig_boltz_kj, 3),
        },
    }

    out_path = ROOT / "xtb_cli_eckart_thermochemistry_corrections.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    for k in ["Challenge_02_ethane_combustion", "Challenge_03_propene_hydrogenation", "Challenge_04a_diels_alder_acrylonitrile"]:
        print(f"\n=== {k} ===")
        print("  ORIG:", out[k]["original_xtb_python_22_1"])
        print("  CORR:", out[k]["corrected_xtb_cli_eckart"])


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Challenge 02 — Gas-Phase Ethane Combustion Enthalpy via PySCF (B3LYP/6-311++G**)
================================================================================
Reaction: C2H6(g) + 7/2 O2(g) -> 2 CO2(g) + 3 H2O(g)
Official NIST reference (LHV, 298.15 K): -1428.70 kJ/mol (-14.807 eV, -341.47 kcal/mol)
Adapted from official exercise_02/pyscf-ase/methane_combustion_pyscf.py.
Uses identical DFT functional & basis set (B3LYP/6-311++G**) as the official PySCF & NWChem exercises.
"""

import json
import shutil
import time
from pathlib import Path

import numpy as np
import ase
import pyscf
from ase import units
from ase.build import molecule
from ase.calculators.calculator import Calculator, all_changes
from ase.io import write
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.thermochemistry import IdealGasThermo
from ase.units import kJ, mol, kcal, invcm
from pyscf import gto, dft, lib

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_pyscf"
GEOM_DIR.mkdir(parents=True, exist_ok=True)

XC_FUNC = "b3lyp"
BASIS_SET = "6-311++g**"
NTHREADS = 12
EXPT_DC_H = -1428.70
lib.num_threads(NTHREADS)


class PySCFCalculator(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self, xc=XC_FUNC, basis=BASIS_SET, multiplicity=1, grid_level=5, conv_tol=1e-10, **kwargs):
        super().__init__(**kwargs)
        self.xc = xc
        self.basis = basis
        self.multiplicity = multiplicity
        self.grid_level = grid_level
        self.conv_tol = conv_tol
        self._dm0 = None
        self.last_s2 = None

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        atoms = self.atoms
        m = gto.M(
            atom=[(s, tuple(p)) for s, p in zip(atoms.get_chemical_symbols(), atoms.positions)],
            basis=self.basis,
            unit="Angstrom",
            charge=0,
            spin=self.multiplicity - 1,
            verbose=0,
        )
        mf = dft.RKS(m) if self.multiplicity == 1 else dft.UKS(m)
        mf.xc = self.xc
        mf.grids.level = self.grid_level
        mf.conv_tol = self.conv_tol
        mf.conv_tol_grad = 1e-7
        mf.max_cycle = 200

        dm0 = self._dm0 if (self._dm0 is not None and np.shape(self._dm0)[-1] == m.nao) else None
        mf.kernel(dm0=dm0)
        if not mf.converged:
            mf = mf.newton()
            mf.kernel(dm0=dm0)
        if not mf.converged:
            raise RuntimeError("PySCF SCF did not converge")
        self._dm0 = mf.make_rdm1()
        if self.multiplicity > 1:
            s2, mult_eff = mf.spin_square()
            self.last_s2 = (float(s2), float(mult_eff))

        self.results["energy"] = float(mf.e_tot * units.Hartree)
        if "forces" in properties:
            g = mf.nuc_grad_method()
            g.grid_response = True
            grad = g.kernel()
            self.results["forces"] = -np.asarray(grad) * (units.Hartree / units.Bohr)


def relax_molecule(name, is_triplet=False, fmax=1e-3):
    atoms = molecule(name)
    atoms.pbc = False
    calc = PySCFCalculator(multiplicity=3 if is_triplet else 1)
    atoms.calc = calc
    opt = BFGS(atoms, logfile=None)
    opt.run(fmax=fmax)
    e_opt = float(atoms.get_potential_energy())
    f_res = float(np.abs(atoms.get_forces()).max())
    write(GEOM_DIR / f"{name}_pyscf_b3lyp_opt.xyz", atoms)
    return atoms, e_opt, opt.nsteps, f_res, calc.last_s2


def analyze_vibrations(name, atoms, e_pot, geometry, symmetrynumber, is_triplet=False):
    import sys
    sys.path.insert(0, str(BASE_DIR.parent))
    from hessian_eckart import analyze_hessian_eckart

    vib_dir = OUT_DIR / f"_tmp_vib_pyscf_{name}"
    if vib_dir.exists():
        shutil.rmtree(vib_dir)

    atoms.calc = PySCFCalculator(multiplicity=3 if is_triplet else 1)
    vib = Vibrations(atoms, name=str(vib_dir), delta=0.01)
    vib.run()
    H_cart = vib.get_vibrations().get_hessian_2d()
    vib.clean()
    if vib_dir.exists():
        shutil.rmtree(vib_dir)

    eck = analyze_hessian_eckart(atoms, H_cart)
    freqs_cm1 = eck["internal_projected_frequencies_cm1"]
    n_imag = eck["n_imag_internal_genuine"]
    internal = [f * invcm for f in freqs_cm1 if f > 0.0]
    zpe = 0.5 * float(np.sum(internal))

    thermo = IdealGasThermo(
        vib_energies=internal,
        potentialenergy=e_pot,
        atoms=atoms,
        geometry=geometry,
        symmetrynumber=symmetrynumber,
        spin=1 if is_triplet else 0,
    )
    h_298 = float(thermo.get_enthalpy(temperature=298.15, verbose=False))
    return freqs_cm1, zpe, h_298, n_imag


def main():
    t0 = time.perf_counter()
    print("=== Challenge 02: Ethane Combustion Enthalpy (PySCF B3LYP/6-311++G**) ===")
    print(f"Functional / Basis : {XC_FUNC.upper()} / {BASIS_SET} (OpenMP threads = {NTHREADS}, PySCF {pyscf.__version__})")
    print("Reaction           : C2H6(g) + 3.5 O2(g) -> 2 CO2(g) + 3 H2O(g)")

    specs = {
        "C2H6": ("nonlinear", 6, False),
        "O2":   ("linear",    2, True),
        "CO2":  ("linear",    2, False),
        "H2O":  ("nonlinear", 2, False),
    }

    results = {}
    summary_species = {}
    for name, (geom, sym, is_triplet) in specs.items():
        atoms, e_opt, steps, f_res, s2_info = relax_molecule(name, is_triplet=is_triplet, fmax=1e-3)
        freqs, zpe, h_298, n_imag = analyze_vibrations(name, atoms, e_opt, geom, sym, is_triplet=is_triplet)
        results[name] = {"atoms": atoms, "e_opt": e_opt, "zpe": zpe, "h_298": h_298}
        summary_species[name] = {
            "formula": atoms.get_chemical_formula(),
            "n_atoms": len(atoms),
            "geometry": geom,
            "symmetry_number": sym,
            "multiplicity": 3 if is_triplet else 1,
            "spin_contamination_S2_mult": s2_info,
            "bfgs_steps": steps,
            "max_residual_force_eV_A": f_res,
            "E_elec_eV": e_opt,
            "E_elec_Ha": e_opt / units.Hartree,
            "ZPE_eV": zpe,
            "H_298K_eV": h_298,
            "H_thermal_eV": h_298 - (e_opt + zpe),
            "n_imaginary_modes": n_imag,
            "frequencies_cm1": [round(x, 2) for x in freqs],
        }
        state = "triplet" if is_triplet else "singlet"
        s2_str = f" | <S^2>={s2_info[0]:.4f}" if s2_info else ""
        print(f"[{name:<4} ({state:<7})] steps={steps:<2} | fmax={f_res:.2e} | E_opt={e_opt:12.6f} eV | ZPE={zpe:.4f} eV | n_imag={n_imag}{s2_str}")

    bonds = {
        "C-C_in_C2H6_A": round(float(results["C2H6"]["atoms"].get_distance(0, 1)), 4),
        "C-H_in_C2H6_A": round(float(results["C2H6"]["atoms"].get_distance(0, 2)), 4),
        "O=O_in_O2_A":   round(float(results["O2"]["atoms"].get_distance(0, 1)), 4),
        "C=O_in_CO2_A":  round(float(results["CO2"]["atoms"].get_distance(0, 1)), 4),
        "O-H_in_H2O_A":  round(float(results["H2O"]["atoms"].get_distance(0, 1)), 4),
    }

    dE_elec = (2.0 * results["CO2"]["e_opt"] + 3.0 * results["H2O"]["e_opt"]) - (results["C2H6"]["e_opt"] + 3.5 * results["O2"]["e_opt"])
    dZPE = (2.0 * results["CO2"]["zpe"] + 3.0 * results["H2O"]["zpe"]) - (results["C2H6"]["zpe"] + 3.5 * results["O2"]["zpe"])
    dE_0K = dE_elec + dZPE
    dH_298 = (2.0 * results["CO2"]["h_298"] + 3.0 * results["H2O"]["h_298"]) - (results["C2H6"]["h_298"] + 3.5 * results["O2"]["h_298"])
    dH_therm = dH_298 - dE_0K

    to_kj = lambda e: float(e / (kJ / mol))
    to_kcal = lambda e: float(e / (kcal / mol))
    dH_kj = to_kj(dH_298)
    abs_err = dH_kj - EXPT_DC_H
    rel_err = 100.0 * abs_err / abs(EXPT_DC_H)

    print(f"\n=== Gas-Phase Ethane Combustion Summary (PySCF {XC_FUNC.upper()}/{BASIS_SET}) ===")
    print(f"Electronic dE_rxn  : {dE_elec:9.4f} eV  ({to_kj(dE_elec):9.2f} kJ/mol)")
    print(f"Zero-Point dZPE    : {dZPE:+9.4f} eV  ({to_kj(dZPE):+9.2f} kJ/mol)")
    print(f"ZPE-Corr dE_0K     : {dE_0K:9.4f} eV  ({to_kj(dE_0K):9.2f} kJ/mol)")
    print(f"Thermal dH_therm   : {dH_therm:+9.4f} eV  ({to_kj(dH_therm):+9.2f} kJ/mol)")
    print(f"Enthalpy dcH_298K  : {dH_298:9.4f} eV  ({dH_kj:9.2f} kJ/mol | {to_kcal(dH_298):8.2f} kcal/mol)")
    print(f"NIST Expt LHV      : {EXPT_DC_H * (kJ / mol):9.4f} eV  ({EXPT_DC_H:9.2f} kJ/mol)")
    print(f"Error vs. NIST     : {abs_err:+9.2f} kJ/mol ({rel_err:+.2f}%)")

    payload = {
        "challenge": "Challenge_02",
        "method": f"PySCF {XC_FUNC.upper()}/{BASIS_SET}",
        "versions": {"ase": ase.__version__, "pyscf": pyscf.__version__},
        "reaction": "C2H6(g) + 3.5 O2(g) -> 2 CO2(g) + 3 H2O(g)",
        "species": summary_species,
        "bond_lengths": bonds,
        "energetics": {
            "dE_elec_eV": dE_elec,
            "dE_elec_kJ_mol": to_kj(dE_elec),
            "dZPE_eV": dZPE,
            "dZPE_kJ_mol": to_kj(dZPE),
            "dE_0K_eV": dE_0K,
            "dE_0K_kJ_mol": to_kj(dE_0K),
            "dH_therm_eV": dH_therm,
            "dH_therm_kJ_mol": to_kj(dH_therm),
            "dcH_298K_eV": dH_298,
            "dcH_298K_kJ_mol": dH_kj,
            "dcH_298K_kcal_mol": to_kcal(dH_298),
            "expt_ref_kJ_mol": EXPT_DC_H,
            "abs_error_kJ_mol": abs_err,
            "rel_error_pct": rel_err,
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_json = OUT_DIR / "ethane_combustion_pyscf.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved structured results to: {out_json} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

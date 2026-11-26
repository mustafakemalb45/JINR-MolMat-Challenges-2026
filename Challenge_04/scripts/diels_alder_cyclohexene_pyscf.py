#!/usr/bin/env python3
"""
Challenge 04b — Example Diels-Alder Reaction Enthalpy via PySCF (wB97X-D3(BJ))
==============================================================================
Official Challenge 04 second requirement:
  "For the example reaction (cycloaddition of 1,3-butadiene and ethene to form
   cyclohexene) calculate the PySCF reaction enthalpy."

Reaction: C4H6(g, 1,3-butadiene) + C2H4(g, ethene) -> C6H10(g, cyclohexene)
Official NIST reference (298.15 K): -166.70 kJ/mol (-1.7277 eV, -39.84 kcal/mol)

Level of theory:
  - Geometry optimization + harmonic frequencies: wB97X + D3(BJ) / def2-SVP (RI-JK density fitting)
    using native `dftd3.pyscf` (`simple-dftd3 1.4.0`, Grimme rational damping for `wb97x`)
  - High-level single-point refinement on optimized geometries: wB97X + D3(BJ) / def2-TZVP
    (eliminating double-zeta basis-set superposition / incompleteness errors!)
"""

import json
import shutil
import time
from pathlib import Path

import numpy as np
import ase
import pyscf
from ase import Atoms, units
from ase.build import molecule
from ase.calculators.calculator import Calculator, all_changes
from ase.collections import g2
from ase.io import read, write
from ase.optimize import BFGS
from ase.thermochemistry import IdealGasThermo
from ase.units import kJ, mol, kcal, invcm
from ase.vibrations import Vibrations
from pyscf import gto, dft, lib
import dftd3.pyscf as d3pyscf

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GEOM_DIR = OUT_DIR / "geometries_pyscf_ex04"
GEOM_DIR.mkdir(parents=True, exist_ok=True)

XC_BASE = "wb97x"
BASIS_OPT = "def2-svp"
BASIS_SP = "def2-tzvp"
NTHREADS = 16
EXPT_DRH_KJ = -166.70
lib.num_threads(NTHREADS)


class PySCFD3Calculator(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self, xc=XC_BASE, basis=BASIS_OPT, density_fit=True, grid_level=4, conv_tol=1e-10, **kwargs):
        super().__init__(**kwargs)
        self.xc = xc
        self.basis = basis
        self.density_fit = density_fit
        self.grid_level = grid_level
        self.conv_tol = conv_tol
        self._dm0 = None

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        atoms = self.atoms
        m = gto.M(
            atom=[(s, tuple(p)) for s, p in zip(atoms.get_chemical_symbols(), atoms.positions)],
            basis=self.basis,
            unit="Angstrom",
            charge=0,
            spin=0,
            verbose=0,
        )
        mf = dft.RKS(m, xc=self.xc)
        if self.density_fit:
            mf = mf.density_fit()
        mf = d3pyscf.energy(mf, version="d3bj")
        mf.grids.level = self.grid_level
        mf.conv_tol = self.conv_tol
        mf.conv_tol_grad = 1e-7
        mf.max_cycle = 200

        dm0 = self._dm0 if (self._dm0 is not None and self._dm0.shape[-1] == m.nao) else None
        mf.kernel(dm0=dm0)
        if not mf.converged:
            raise RuntimeError("PySCF SCF did not converge")
        self._dm0 = mf.make_rdm1()

        self.results["energy"] = float(mf.e_tot * units.Hartree)
        if "forces" in properties:
            g = mf.nuc_grad_method()
            g.grid_response = True
            grad = g.kernel()
            self.results["forces"] = -np.asarray(grad) * (units.Hartree / units.Bohr)


def build_species(name):
    if name == "C4H6":
        return molecule("butadiene")
    if name == "C2H4":
        return molecule("C2H4")
    if name == "C6H10":
        if "cyclohexene" in g2.names:
            return molecule("cyclohexene")
        symbols = ["C"] * 6 + ["H"] * 10
        positions = [
            [ 0.000,  0.668,  1.258],
            [ 0.000, -0.668,  1.258],
            [-0.145, -1.495, -0.002],
            [ 0.258, -0.748, -1.275],
            [-0.258,  0.748, -1.275],
            [ 0.145,  1.495, -0.002],
            [ 0.032,  1.225,  2.193],
            [ 0.032, -1.225,  2.193],
            [ 0.453, -2.411,  0.088],
            [-1.193, -1.825, -0.082],
            [ 1.351, -0.822, -1.352],
            [-0.145, -1.262, -2.155],
            [-1.351,  0.822, -1.352],
            [ 0.145,  1.262, -2.155],
            [ 1.193,  1.825, -0.082],
            [-0.453,  2.411,  0.088],
        ]
        return Atoms(symbols=symbols, positions=positions)
    raise ValueError(name)


def single_point_tzvp(atoms):
    m = gto.M(
        atom=[(s, tuple(p)) for s, p in zip(atoms.get_chemical_symbols(), atoms.positions)],
        basis=BASIS_SP,
        unit="Angstrom",
        charge=0,
        spin=0,
        verbose=0,
    )
    mf_bare = dft.RKS(m, xc=XC_BASE).density_fit()
    mf_bare.grids.level = 5
    mf_bare.conv_tol = 1e-10
    mf_d3 = d3pyscf.energy(mf_bare, version="d3bj")
    mf_d3.kernel()
    if not mf_d3.converged:
        raise RuntimeError("PySCF def2-TZVP SP did not converge")
    return float(mf_d3.e_tot * units.Hartree)


def main():
    t0 = time.perf_counter()
    print("=== Challenge 04b: Example Diels-Alder Reaction via PySCF ===")
    print(f"Opt/Freq Level     : {XC_BASE.upper()}-D3(BJ) / {BASIS_OPT} (RI-JK DF, {NTHREADS} threads, PySCF {pyscf.__version__})")
    print(f"SP Refinement      : {XC_BASE.upper()}-D3(BJ) / {BASIS_SP} // {BASIS_OPT}")
    print("Reaction           : C4H6(1,3-butadiene) + C2H4(ethene) -> C6H10(cyclohexene)")

    species_list = [
        ("C4H6",  "1,3-butadiene", 2),
        ("C2H4",  "ethene",        4),
        ("C6H10", "cyclohexene",   2),
    ]

    results = {}
    summary_species = {}
    for label, disp, sym in species_list:
        t_sp = time.perf_counter()
        atoms = build_species(label)
        atoms.pbc = False
        atoms.calc = PySCFD3Calculator(xc=XC_BASE, basis=BASIS_OPT, density_fit=True, grid_level=4)

        traj_file = GEOM_DIR / f"{label}_pyscf_opt.traj"
        opt = BFGS(atoms, logfile=None, trajectory=str(traj_file))
        opt.run(fmax=0.001)
        e_opt = float(atoms.get_potential_energy())
        f_res = float(np.abs(atoms.get_forces()).max())
        write(GEOM_DIR / f"{label}_pyscf_opt.xyz", atoms)

        # Analytic Hessian / finite-diff Vibrations (matching official script delta=0.01)
        vib_dir = OUT_DIR / f"_tmp_vib_pyscf_ex04_{label}"
        if vib_dir.exists():
            shutil.rmtree(vib_dir)
        atoms.calc = PySCFD3Calculator(xc=XC_BASE, basis=BASIS_OPT, density_fit=True, grid_level=4)
        import sys
        sys.path.insert(0, str(BASE_DIR.parent))
        from hessian_eckart import analyze_hessian_eckart

        vib = Vibrations(atoms, name=str(vib_dir), delta=0.01)
        vib.run()
        H_cart = vib.get_vibrations().get_hessian_2d()
        vib.clean()
        if vib_dir.exists():
            shutil.rmtree(vib_dir)

        eck = analyze_hessian_eckart(atoms, H_cart)
        freqs = eck["internal_projected_frequencies_cm1"]
        n_imag = eck["n_imag_internal_genuine"]
        internal = [f * invcm for f in freqs if f > 0.0]
        zpe = 0.5 * float(np.sum(internal))

        thermo = IdealGasThermo(
            vib_energies=internal,
            potentialenergy=e_opt,
            atoms=atoms,
            geometry="nonlinear",
            symmetrynumber=sym,
            spin=0,
        )
        h_298_svp = float(thermo.get_enthalpy(temperature=298.15, verbose=False))
        h_corr = h_298_svp - e_opt  # ZPE + thermal enthalpy correction

        # Single-point def2-TZVP energy refinement
        e_tzvp = single_point_tzvp(atoms)
        h_298_tzvp = e_tzvp + h_corr

        results[label] = {
            "atoms": atoms, "e_svp": e_opt, "e_tzvp": e_tzvp,
            "zpe": zpe, "h_svp": h_298_svp, "h_tzvp": h_298_tzvp,
        }
        summary_species[label] = {
            "formula": atoms.get_chemical_formula(),
            "n_atoms": len(atoms),
            "symmetry_number": sym,
            "bfgs_steps": opt.nsteps,
            "max_residual_force_eV_A": f_res,
            "E_elec_svp_eV": e_opt,
            "E_elec_tzvp_eV": e_tzvp,
            "ZPE_eV": zpe,
            "H_corr_eV": h_corr,
            "H_298K_svp_eV": h_298_svp,
            "H_298K_tzvp_eV": h_298_tzvp,
            "n_imaginary_modes": n_imag,
            "lowest_5_freqs_cm1": [round(x, 2) for x in freqs[:5]],
            "elapsed_s": round(time.perf_counter() - t_sp, 1),
        }
        print(
            f"[{label:<5} ({disp:<13})] steps={opt.nsteps:<2} | fmax={f_res:.2e} | "
            f"E_svp={e_opt:13.6f} eV | E_tzvp={e_tzvp:13.6f} eV | ZPE={zpe:.4f} eV | n_imag={n_imag} ({summary_species[label]['elapsed_s']}s)"
        )

    r = results
    to_kj = lambda e: float(e / (kJ / mol))
    to_kcal = lambda e: float(e / (kcal / mol))

    dE_svp = r["C6H10"]["e_svp"] - (r["C4H6"]["e_svp"] + r["C2H4"]["e_svp"])
    dE_tzvp = r["C6H10"]["e_tzvp"] - (r["C4H6"]["e_tzvp"] + r["C2H4"]["e_tzvp"])
    dZPE = r["C6H10"]["zpe"] - (r["C4H6"]["zpe"] + r["C2H4"]["zpe"])
    dH_svp = r["C6H10"]["h_svp"] - (r["C4H6"]["h_svp"] + r["C2H4"]["h_svp"])
    dH_tzvp = r["C6H10"]["h_tzvp"] - (r["C4H6"]["h_tzvp"] + r["C2H4"]["h_tzvp"])
    dH_therm = dH_svp - (dE_svp + dZPE)

    bonds = {
        "C=C_butadiene_A": round(float(r["C4H6"]["atoms"].get_distance(0, 1)), 4),
        "C=C_ethene_A": round(float(r["C2H4"]["atoms"].get_distance(0, 1)), 4),
        "C=C_cyclohexene_A": round(float(r["C6H10"]["atoms"].get_distance(0, 1)), 4),
    }

    print(f"\n=== PySCF Diels-Alder Summary: C4H6 + C2H4 -> C6H10 ===")
    print(f"wB97X-D3(BJ)/def2-SVP            : dE={to_kj(dE_svp):8.2f} | dZPE={to_kj(dZPE):+6.2f} | dH_th={to_kj(dH_therm):+6.2f} | drH_298K={to_kj(dH_svp):8.2f} kJ/mol (err={to_kj(dH_svp)-EXPT_DRH_KJ:+.2f} kJ/mol)")
    print(f"wB97X-D3(BJ)/def2-TZVP//def2-SVP : dE={to_kj(dE_tzvp):8.2f} | dZPE={to_kj(dZPE):+6.2f} | dH_th={to_kj(dH_therm):+6.2f} | drH_298K={to_kj(dH_tzvp):8.2f} kJ/mol (err={to_kj(dH_tzvp)-EXPT_DRH_KJ:+.2f} kJ/mol)")
    print(f"NIST Experimental Ref            : {EXPT_DRH_KJ:8.2f} kJ/mol")

    payload = {
        "challenge": "Challenge_04b",
        "method_opt_freq": f"{XC_BASE.upper()}-D3(BJ)/{BASIS_OPT} (RI-JK DF)",
        "method_sp": f"{XC_BASE.upper()}-D3(BJ)/{BASIS_SP}//{BASIS_OPT}",
        "versions": {"ase": ase.__version__, "pyscf": pyscf.__version__, "simple_dftd3": "1.4.0"},
        "reaction": "C4H6(g, 1,3-butadiene) + C2H4(g, ethene) -> C6H10(g, cyclohexene)",
        "species": summary_species,
        "bond_lengths": bonds,
        "energetics": {
            "dE_elec_svp_kJ_mol": to_kj(dE_svp),
            "dE_elec_tzvp_kJ_mol": to_kj(dE_tzvp),
            "dZPE_kJ_mol": to_kj(dZPE),
            "dH_therm_kJ_mol": to_kj(dH_therm),
            "drH_298K_svp_eV": dH_svp,
            "drH_298K_svp_kJ_mol": to_kj(dH_svp),
            "drH_298K_svp_kcal_mol": to_kcal(dH_svp),
            "abs_error_svp_kJ_mol": to_kj(dH_svp) - EXPT_DRH_KJ,
            "rel_error_svp_pct": 100.0 * (to_kj(dH_svp) - EXPT_DRH_KJ) / abs(EXPT_DRH_KJ),
            "drH_298K_tzvp_eV": dH_tzvp,
            "drH_298K_tzvp_kJ_mol": to_kj(dH_tzvp),
            "drH_298K_tzvp_kcal_mol": to_kcal(dH_tzvp),
            "abs_error_tzvp_kJ_mol": to_kj(dH_tzvp) - EXPT_DRH_KJ,
            "rel_error_tzvp_pct": 100.0 * (to_kj(dH_tzvp) - EXPT_DRH_KJ) / abs(EXPT_DRH_KJ),
            "expt_ref_kJ_mol": EXPT_DRH_KJ,
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_json = OUT_DIR / "diels_alder_cyclohexene_pyscf.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved structured results to: {out_json} ({payload['elapsed_s']} s)")


if __name__ == "__main__":
    main()

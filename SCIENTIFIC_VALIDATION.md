# Scientific Validation & Independent Quality-Assurance Audit

This document summarizes the cross-challenge verification checks performed across `JINR-MolMat-Challenges-2026` to confirm that all calculations are physically consistent, numerically converged, independently reproduced from raw outputs, and documented without unsupported claims. For the full 16-point item-by-item audit with formal classifications, see [FINAL_SCIENTIFIC_AUDIT_REPORT.md](FINAL_SCIENTIFIC_AUDIT_REPORT.md).

---

## 1. Hardware & Numerical Precision Audit (Challenge 01)

- **Blackwell RTX 5090 (`sm_120`) Verification:** Verified native CUDA `float64` matrix multiplication (`|CPU - GPU| = 0.000e+00`) and autograd (`max diff = 3.638e-12`).
- **MACE GPU vs. CPU Parity:** Both `MACE-OFF23 (medium)` and `MACE-MP-0 (medium + D3)` produced machine-precision GPU-vs-CPU parity on $\mathrm{H_2O}$ ($|\Delta E| = 0.00\text{ eV}$, $|\Delta F| \le 3.89 \times 10^{-15}\text{ eV/\AA}$).
- **MKL BLAS/LAPACK Integrity:** Both `molmatmodel` and `qm_backends` use Intel MKL-backed `NumPy 2.4.6`, resolving the Windows OpenBLAS access violation previously encountered in ASE neighbor-list builds.

---

## 2. Raw-Output Arithmetic, Stoichiometry, Charge, Spin & Multiplicity Audit (Challenges 02–05)

All reaction enthalpies in Challenges 02–04 were independently recomputed directly from raw species total energies, ZPEs, and thermal corrections stored in `Challenge_0X/outputs/*.json`; all matched reported table values to $< 10^{-6}\text{ kJ/mol}$.

| Challenge | Reaction / System | Atom Conservation | Spin / Electronic State & Isomer Verification |
| :--- | :--- | :--- | :--- |
| **02** | $\mathrm{C_2H_6 + 3.5\,O_2 \to 2\,CO_2 + 3\,H_2O}$ | `2 C, 6 H, 7 O` balanced | $\mathrm{O_2}$ treated as triplet ($S=1, 2S+1=3$): PySCF UKS $\langle S^2\rangle = 2.0088$; MOPAC `TRIPLET UHF`; GFN2-xTB via `initial_magnetic_moments=[1,1]` (verified identical to `xtb 6.7.1 CLI --uhf 2`, $-215.034769\text{ eV}$; note spin-restricted open-shell GFN2-xTB places triplet $+6.92\text{ kJ/mol}$ above singlet); MACE-MP-0 `spin=1` in `IdealGasThermo`. |
| **03** | $\mathrm{C_3H_6 + H_2 \to C_3H_8}$ | `3 C, 8 H` balanced | All closed-shell singlets. ASE G2 `C3H6_Cs` verified as **propene** ($r_{\mathrm{C=C}} = 1.319\text{–}1.333\text{ \AA}$, $r_{\mathrm{C-C}} = 1.490\text{–}1.497\text{ \AA}$), not cyclopropane (`C3H6_D3h`). |
| **04a** | $\mathrm{C_4H_6 + C_3H_3N \to C_7H_9N}$ | `7 C, 9 H, 1 N` balanced | All closed-shell singlets. Both `eq` and `ax` half-chair conformers optimized (`n_imag=0`); `eq` is the lower-energy half-chair across all 3 methods ($\Delta H_\mathrm{ax-eq} = +0.72\text{ to }+2.39\text{ kJ/mol}$). |
| **04b** | $\mathrm{C_4H_6 + C_2H_4 \to C_6H_{10}}$ | `6 C, 10 H` balanced | All closed-shell singlets; cyclohexene half-chair ($C_2$) verified ($r_{\mathrm{C=C}} = 1.3352\text{ \AA}$). |
| **05** | $\mathrm{C_{24}H_{12} \cdots C_{24}H_{12}}$ (72 atoms) | `48 C, 24 H` balanced | Closed-shell neutral singlets; planar $D_{6h}$ monomer relaxed prior to constrained 1D slip-stacked ($\Delta x = 1.42\text{ \AA}$) 47-point $z$-scan. |

---

## 3. Stationary-Point Verification (`n_imag == 0`) & Local vs. Global Minima

Every geometry optimization in Challenges 02–04 converged tightly (`fmax <= 5e-4 eV/Å` for MACE/MOPAC/xTB; `fmax <= 1e-3 eV/Å` for PySCF) and passed finite-difference harmonic frequency verification (`delta = 0.01 Å`) with **40/40 species-method combinations showing zero imaginary internal modes (`n_imag = 0`)**:
- Challenge 02: 16/16 (`C2H6`, `O2`, `CO2`, `H2O` $\times$ 4 methods) — `n_imag = 0`.
- Challenge 03: 9/9 (`H2`, `C3H6`, `C3H8` $\times$ 3 methods) — `n_imag = 0`.
- Challenge 04a: 12/12 (`C4H6`, `C3H3N`, `C7H9N_eq`, `C7H9N_ax` $\times$ 3 methods) — `n_imag = 0`.
- Challenge 04b: 3/3 (`C4H6`, `C2H4`, `C6H10` via PySCF) — `n_imag = 0`.

**Local vs. Global Minimum Distinction:**
- *Challenges 02 & 03:* Small rigid/single-conformer molecules (`C2H6` staggered $D_{3d}$, `C3H8` staggered $C_{2v}$, `C3H6` $C_s$, linear/triatomic species) are unambiguous global gas-phase minima.
- *Challenge 04a:* Only the two lowest-energy half-chair conformers (`eq` and `ax`) of 4-cyanocyclohexene were sampled; higher-energy boat/twist-boat conformations were not enumerated. Trans-1,3-butadiene ($s$-*trans*, $C_{2h}$) is the global conformer; $s$-*cis* lies $\sim 12\text{ kJ/mol}$ higher.
- *Challenge 04b:* Cyclohexene half-chair ($C_2$) is the well-established global minimum.
- *Challenge 05:* The 47-point rigid-monomer $z$-scan at fixed slip $\Delta x = 1.42\text{ \AA}$ locates the **constrained 1D minimum** along that fixed stack coordinate, not the unconstrained 216-DOF global minimum (which involves slight monomer relaxation, rotation, and lateral slip).

---

## 4. Thermochemistry Decomposition & Reference Audit

- **No Double Counting in MOPAC:** MOPAC `FINAL HEAT OF FORMATION` already incorporates 298.15 K ZPE and thermal enthalpy; ZPE/thermal terms were excluded from MOPAC reaction enthalpies, while harmonic frequencies were computed strictly to confirm `n_imag = 0`. Both raw elemental heats of formation ($\mathrm{O_2}$, $\mathrm{H_2}$) and standard-state elemental references ($\Delta_f H^\circ \equiv 0$) are reported side by side.
- **Electronic Energy Decomposition:** `PySCF`, `GFN2-xTB`, and `MACE` separate $\Delta E_\mathrm{elec}$, $\Delta\mathrm{ZPE}$, $\Delta E_{0\mathrm{K}}$, $\Delta H_\mathrm{therm}(0\to 298.15\text{ K})$, and $\Delta_r H^\circ_{298.15\text{ K}}$ using CODATA constants from `ase.units`.
- **NIST / ATcT / Literature Reference Verification:**
  - *Challenge 02:* Course/NIST LHV = $-1428.70\text{ kJ/mol}$ (`C2H6 = -83.8`); current ATcT/NIST (CAS 74-84-0, `-84.05 ± 0.11`) yields $-1428.46\text{ kJ/mol}$ ($\Delta = 0.24\text{ kJ/mol}$).
  - *Challenge 03:* Course/NIST = $-125.11\text{ kJ/mol}$ (`C3H6 = +20.41`, `C3H8 = -104.7`); current ATcT/NIST (`+20.08 ± 0.17`, `-105.00 ± 0.15`) yields $-125.08\text{ kJ/mol}$ ($\Delta = 0.03\text{ kJ/mol}$).
  - *Challenge 04a:* **4-cyanocyclohexene (CAS 100-45-8) has NO evaluated experimental gas-phase $\Delta_f H^\circ$ in NIST Chemistry WebBook.** Accordingly, `+120.5 ± 1.5 kJ/mol` ($\Delta_r H^\circ = -170.10\text{ kJ/mol}$) is explicitly attributed to the instructor's course README (`exercise_04/README.md`) rather than NIST.
  - *Challenge 04b:* NIST cyclohexene Diels–Alder $\Delta_r H^\circ = -166.70\text{ kJ/mol}$ (ATcT: $-4.24 - (111.23 + 52.47) = -167.94\text{ kJ/mol}$).
  - *Verified DOIs (Challenges 05 & 06):* Sedlák et al. 2013 (`10.1021/ct400036b`), Al-Hamdani et al. 2021 (`10.1038/s41467-021-24119-3`), Skinner et al. 2013 (`10.1063/1.4790861`), Soper 2013 (`10.1155/2013/279463`), Holz et al. 2000 (`10.1039/B005319H`), Yeh & Hummer 2004 (`10.1021/jp0477147`).

---

## 5. Key Diagnostic Audits Performed

1. **Challenge 02 GFN2-xTB Spin & Combustion Audit:** Verified that `xtb-python`'s `XTB` calculator ignores `uhf=` and uses `Atoms.initial_magnetic_moments` (`ase.build.molecule("O2")` assigns `[1.0, 1.0]`, giving `-215.034769 eV`, matching `xtb 6.7.1 CLI --gfn 2 --uhf 2` to all digits). Standard GFN2-xTB is spin-restricted open-shell (non-spin-polarized), placing triplet $\mathrm{O_2}$ $+6.92\text{ kJ/mol}$ above singlet $\mathrm{O_2}$; the $-746.16\text{ kJ/mol}$ ($-52.23\%$) ethane combustion deviation is primarily an intrinsic tight-binding parameterization bias for bond breaking/redox energies.
2. **Challenge 04b PySCF LibXC, VV10=OFF, and BSSE vs. BSIE Audit:**
   - Inspected LibXC metadata in `PySCF 2.15.1` (`libxc 7.1.2`): confirmed `wb97x_v` (ID 466) and `wb97m_v` (ID 531) activate VV10 (`nlc = (((6.0, 0.01), 1),)`) by default. Earlier benchmark files that inadvertently retained VV10 alongside D3(BJ) were replaced by `diels_alder_cyclohexene_pyscf_audit.py` with VV10 explicitly disabled (`mf.nlc = ""`, `mf.do_nlc = lambda *a, **kw: False`, verified $E_\mathrm{nlc} = 0.0$).
   - Clean `ωB97M-D3(BJ)/def2-TZVP (VV10=OFF)` gives **$-172.63\text{ kJ/mol}$** ($-3.56\%$, within $0.72\text{ kJ/mol}$ of `MACE-OFF23`'s $-173.35\text{ kJ/mol}$), and `def2-QZVP` gives **$-170.87\text{ kJ/mol}$** ($-2.50\%$).
   - Quantitatively decomposed the $+30.46\text{ kJ/mol}$ `def2-SVP → def2-TZVP` basis shift via adduct-geometry triplet fragment Boys–Bernardi counterpoise calculations: **fragment BSSE reduction = $+9.22\text{ kJ/mol}$ ($\approx 30\%$; $-12.27 \to -3.04\text{ kJ/mol}$)** and **intrinsic BSIE = $+21.24\text{ kJ/mol}$ ($\approx 70\%$)**. The `def2-TZVP → def2-QZVP` residual shift is $+1.68\text{ to }+1.76\text{ kJ/mol}$.
3. **Challenge 05 Finer-Grid & Cutoff Audit:** 47-point fine scan ($\Delta z = 0.025\text{ \AA}$ in $3.20\text{–}3.60\text{ \AA}$, extending to $10.0\text{ \AA}$) revealed bare `MACE-MP-0`'s true spline minimum at $3.689\text{ \AA}$ ($-71.57\text{ kJ/mol}$), exact MLIP cutoff truncation ($5.0\text{ \AA}$ for `MACE-OFF23`, $6.0\text{ \AA}$ for bare `MACE-MP-0`), heavy double counting in `MACE-MP-0+D3` ($-162.63\text{ kJ/mol}$), and the long-range quadrupole repulsion barrier in `GFN2-xTB` ($+6.8\text{ kJ/mol}$ at $7.0\text{ \AA}$).
4. **Challenge 06 Water MD Deep Audit:** Verified exact COM conservation ($\le 1.97 \times 10^{-13}\text{ \AA}$), exact periodic unwrapping (`max_O_step <= 0.097 Å`), sound RDF tail normalization ($g_\mathrm{OO}(r \ge 4.2\text{ \AA}) = 1.000\text{–}1.041$), and CUDA `float32` chaotic divergence (`0.0598 Å` frame-0 RMSD between `run1` and `run4`). Explicitly flagged three physical limitations: (i) residual $E_\mathrm{pot}$ equilibration drift ($-0.15\text{ to }-0.63\text{ eV}$), (ii) subdiffusive scaling ($\alpha_\mathrm{MO} = 0.553\text{–}0.862 < 1$), and (iii) un-minimized cubic lattice heating in the supplemental weak-friction 10 ps run ($T = 516.7\text{ K}$ after $2.0\text{ ps}$, $\langle T \rangle = 325.7\text{ K}$).

---

## 6. Documented Platform Blockers (Zero Fabrications)

- **`NWChem` (Challenges 01 & 02):** `BLOCKED` on native `win-64` without WSL2. Syntax-verified Linux/WSL2 scripts are preserved; identical all-electron `B3LYP/6-31G*` and `B3LYP/6-311++G**` calculations were executed natively via `PySCF 2.15.1`.
- **Optional `Quantum ESPRESSO pw.x` & `ALIGNN/DGL` (Exercise 01):** `BLOCKED` on native `win-64` without WSL2 (no `conda-forge win-64` QE build; `data.dgl.ai` wheel index unreachable and PyPI `dgl 2.2.1` incompatible with `PyTorch 2.11+cu128` required for RTX 5090 `sm_120`).

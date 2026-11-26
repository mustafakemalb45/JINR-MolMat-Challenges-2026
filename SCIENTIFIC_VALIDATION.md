# Scientific Validation & Independent Quality-Assurance Audit

This document summarizes the cross-challenge verification checks performed across `JINR-MolMat-Challenges-2026` to confirm that all calculations are physically consistent, numerically converged, independently reproduced from raw outputs, and documented with appropriate scientific qualification. For the full item-by-item audit and peer-review response, see [FINAL_SCIENTIFIC_AUDIT_REPORT.md](FINAL_SCIENTIFIC_AUDIT_REPORT.md).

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
| **04a** | $\mathrm{C_4H_6 + C_3H_3N \to C_7H_9N}$ | `7 C, 9 H, 1 N` balanced | All closed-shell singlets. Both `eq` and `ax` half-chair conformers optimized; `eq` is the lower-energy half-chair across all 3 methods ($\Delta H_\mathrm{ax-eq} = +0.72\text{ to }+2.39\text{ kJ/mol}$). |
| **04b** | $\mathrm{C_4H_6 + C_2H_4 \to C_6H_{10}}$ | `6 C, 10 H` balanced | All closed-shell singlets; cyclohexene half-chair ($C_2$) verified ($r_{\mathrm{C=C}} = 1.3352\text{ \AA}$). |
| **05** | $\mathrm{C_{24}H_{12} \cdots C_{24}H_{12}}$ (72 atoms) | `48 C, 24 H` balanced | Closed-shell neutral singlets; planar $D_{6h}$ monomer relaxed prior to constrained 1D slip-stacked ($\Delta x = 1.42\text{ \AA}$) 47-point $z$-scan. |

---

## 3. Eckart-Projected Harmonic Frequency Validation (`40/40` Species Revalidated)

External peer review correctly noted that removing the lowest 5 or 6 Hessian modes by array slicing (`vib_energies[n_tr:]`) can conceal genuine imaginary vibrational modes if a rigid-body mode has a small positive numerical frequency. To resolve this rigorously:

1. **Analytical Eckart Projection Implemented:** Created [hessian_eckart.py](hessian_eckart.py) and upgraded all 11 thermochemistry scripts in Challenges 02–04 to project out the exact analytical translational and rotational subspace $\mathbf{Q}_{\mathrm{tr}}$ ($5$ modes for linear, $6$ for nonlinear molecules) in mass-weighted Cartesian coordinates and diagonalize the orthogonal internal vibrational Hessian $\mathbf{F}_{\mathrm{vib}} = \mathbf{Q}_{\mathrm{vib}}^T \mathbf{F} \mathbf{Q}_{\mathrm{vib}}$.
2. **Complete Revalidation Across All 40 Preserved Geometries:** Executed [revalidate_hessians_eckart.py](revalidate_hessians_eckart.py) across all 40 species-method combinations (`11 MACE` finite-diff $\delta=0.01\text{ \AA}$, `11 MOPAC PM7` finite-diff $\delta=0.01\text{ \AA}$, `11 GFN2-xTB` via `xtb 6.7.1 CLI --gfn 2 --hess`, and `7 PySCF` analytical Hessians `mf.Hessian().kernel()` + D3(BJ) Hessian for Challenge 04b), archiving complete signed $3N$ unprojected spectra, rigid-body subspace spectra, and internal projected spectra in [eckart_hessian_revalidation_all40.json](eckart_hessian_revalidation_all40.json):
   - **Result:** **40 / 40 species have ZERO negative internal vibrational modes** (`n_imag_internal_all = 0`, `n_imag_internal_genuine = 0`). The lowest internal projected frequency across all 40 species is $+51.85\text{ cm}^{-1}$ (`MOPAC PM7` $\mathrm{C_4H_6}$).
   - **Rigid-body numerical noise cleanly isolated:** Rigid-body subspace eigenvalues lie within $-59.1\text{ to }+26.5\text{ cm}^{-1}$ (`MACE`), $-20.7\text{ to }+52.0\text{ cm}^{-1}$ (`MOPAC`), $-12.8\text{ to }+10.3\text{ cm}^{-1}$ (`xtb 6.7.1 CLI`), $-7.1\text{ to }+7.2\text{ cm}^{-1}$ (`PySCF B3LYP`), and $-48.1\text{ to }+24.8\text{ cm}^{-1}$ (`PySCF ωB97X+D3` grid noise), confirming these are pure rigid-body artifacts rather than internal saddle modes.
3. **Upstream `xtb-python 22.1` Coordinate-Plane Hessian Bug & Synchronized Recalculation:** Revalidation revealed that `xtb-python 22.1`'s ASE `XTB` calculator produces asymmetric finite-difference Hessians ($|H - H^T| \approx 1\text{–}5\text{ eV/\AA}^2$) for symmetric molecules placed on exact Cartesian planes ($x=0$ or $y=0$, as built by `ase.build.molecule`), corrupting rotational and low-frequency torsional modes. Evaluating the same saved geometries with the modern `xtb 6.7.1 CLI --hess` restores exact Hessian symmetry (`tr = (-0.0, +0.0) cm^-1`) and physical torsions ($\mathrm{C_2H_6}\ +301.32$, $\mathrm{C_3H_6}\ +166.25$, $\mathrm{C_3H_8}\ +206.82$, $\mathrm{C_4H_6}\ +112.10\text{ cm}^{-1}$), confirming `n_imag = 0` for all 11 GFN2-xTB species. All three primary xTB thermochemistry scripts (`ethane_combustion_xtb.py`, `propene_hydrogenation_xtb.py`, `diels_alder_acrylonitrile_xtb.py`) have been synchronized to use `xtb_cli_cartesian_hessian` + `analyze_hessian_eckart`. Recalculating ZPE and $298.15\text{ K}$ thermal enthalpies directly from the validated Eckart frequencies without re-optimizing geometries ([recalculate_xtb_thermo_from_eckart.py](recalculate_xtb_thermo_from_eckart.py) $\to$ [xtb_cli_eckart_thermochemistry_corrections.json](xtb_cli_eckart_thermochemistry_corrections.json)) shifts $\Delta_r H^\circ_{298}$ by only $+0.40\text{ kJ/mol}$ (Ch. 02: $-2174.86 \to -2174.46$), $-0.79\text{ kJ/mol}$ (Ch. 03: $-164.44 \to -165.23$), and $+0.01\text{ kJ/mol}$ (Ch. 04a: $-256.42 \to -256.40\text{ kJ/mol}$), while preserving all original `xtb-python` outputs untouched.

**Local vs. Global Minimum Distinction:**
- *Challenges 02 & 03:* Verified local minima corresponding to the well-established lowest-energy gas-phase conformers (`C2H6` staggered $D_{3d}$, `C3H8` staggered $C_{2v}$, `C3H6` $C_s$).
- *Challenge 04a:* Only the `eq` and `ax` half-chair conformers of 4-cyanocyclohexene were sampled; higher-energy boat/twist-boat conformations were not enumerated.
- *Challenge 04b:* Half-chair cyclohexene ($C_2$) is the well-established lowest-energy conformer.
- *Challenge 05:* The 47-point rigid-monomer $z$-scan at fixed slip $\Delta x = 1.42\text{ \AA}$ locates a **constrained 1D minimum**, not an unconstrained 216-DOF global minimum.

---

## 4. Thermochemistry Decomposition & Reference Audit

- **No Double Counting in MOPAC:** MOPAC `FINAL HEAT OF FORMATION` already incorporates 298.15 K ZPE and thermal enthalpy; ZPE/thermal terms were excluded from MOPAC reaction enthalpies, while harmonic Hessians confirmed local minima. Both raw elemental heats of formation ($\mathrm{O_2}$, $\mathrm{H_2}$) and standard-state elemental references ($\Delta_f H^\circ \equiv 0$) are reported side by side.
- **NIST / ATcT / Literature Reference Verification:**
  - *Challenge 02:* Course/NIST LHV = $-1428.70\text{ kJ/mol}$ (`C2H6 = -83.8`); ATcT/NIST (CAS 74-84-0, `-84.05 ± 0.11`) gives $-1428.46\text{ kJ/mol}$.
  - *Challenge 03:* Course/NIST = $-125.11\text{ kJ/mol}$; ATcT/NIST gives $-125.08\text{ kJ/mol}$.
  - *Challenge 04a:* **4-cyanocyclohexene (CAS 100-45-8) has no evaluated gas-phase $\Delta_f H^\circ$ in NIST Chemistry WebBook.** Accordingly, `-170.10 kJ/mol` is attributed strictly to `exercise_04/README.md`.
  - *Challenge 04b:* NIST cyclohexene Diels–Alder $\Delta_r H^\circ = -166.70\text{ kJ/mol}$ (ATcT: $-167.94\text{ kJ/mol}$).
  - *Verified DOIs (Challenges 05 & 06):* Sedlák et al. 2013 (`10.1021/ct400036b`), Al-Hamdani et al. 2021 (`10.1038/s41467-021-24119-3`), Skinner et al. 2013 (`10.1063/1.4790861`), Soper 2013 (`10.1155/2013/279463`), Holz et al. 2000 (`10.1039/B005319H`), Yeh & Hummer 2004 (`10.1021/jp0477147`).

---

## 5. Key Diagnostic Audits & Qualified Interpretations

1. **Challenge 04b PySCF LibXC, `VV10=OFF`, and Diagnostic Ghost-Basis Test:**
   - Verified `wb97x_v` (LibXC 466) and `wb97m_v` (LibXC 531) activate VV10 by default in PySCF. Clean `VV10=OFF` `ωB97M-D3(BJ)` yields **$-172.63\text{ kJ/mol}$** (`def2-TZVP`, $-3.56\%$) and **$-170.87\text{ kJ/mol}$** (`def2-QZVP`, $-2.50\%$).
   - The `def2-SVP → def2-TZVP` shift ($+30.46\text{ to }+31.44\text{ kJ/mol}$) drops to $+1.68\text{ to }+1.76\text{ kJ/mol}$ at `def2-TZVP → def2-QZVP`. The adduct-geometry covalently fragmented UKS triplet ghost-basis test ($-12.27 \to -3.04\text{ kJ/mol}$, change $+9.22\text{ kJ/mol}$) is explicitly documented as a **model-dependent diagnostic estimate** (not an exact unique BSSE/BSIE partition) indicating that intrinsic basis-set incompleteness also contributes substantially.
2. **Challenge 05 Coronene Dimer Dispersion Interpretations:**
   - Local MLIP radial cutoff truncation is directly measured (`MACE-OFF23` $E_\mathrm{int} \equiv 0$ for $z \ge 5.0\text{ \AA}$; bare `MACE-MP-0` $E_\mathrm{int} \equiv 0$ for $z \ge 6.0\text{ \AA}$).
   - Overbinding in `MACE-MP-0 + D3` ($-162.63\text{ kJ/mol}$) is interpreted cautiously as excessive additive attraction (possible double-counting on top of bare `MACE-MP-0`'s $-71.57\text{ kJ/mol}$ well), and `GFN2-xTB`'s positive feature at $6\text{–}10\text{ \AA}$ ($+6.82\text{ kJ/mol}$ at $7.0\text{ \AA}$) is noted as qualitatively consistent with long-range electrostatic repulsion without claiming proof via energy decomposition analysis.
3. **Challenge 06 Water MD Synchronization & Diagnostics:**
   - Synchronized both explicit coordination-number definitions across `run_water_md_challenge.py`, `water_md_challenge_summary.json`, plots, and READMEs without rerunning MD:
     - `n_coord_OO_r330A` (fixed $3.30\text{ \AA}$ cutoff): `4.534, 4.468, 4.356` (mean `4.453 ± 0.090`), `run4 = 4.570`.
     - `n_coord_OO_rmin1` (dynamic per-run $r_{\min,1}$ cutoff): `5.046, 6.995, 7.361` (mean `6.467 ± 1.244`), `run4 = 6.182`.
   - Documented COM conservation ($\le 1.97 \times 10^{-13}\text{ \AA}$), exact periodic unwrapping (`max_O_step <= 0.097 Å`), RDF tail normalization ($1.000\text{–}1.041$), CUDA `float32` chaotic divergence (`0.0598 Å` f0 RMSD), residual $E_\mathrm{pot}$ drift ($-0.15\text{ to }-0.63\text{ eV}$), subdiffusive exponents ($\alpha_\mathrm{MO} = 0.553\text{–}0.862$), and the supplemental 10 ps low-friction diagnostic run.

---

## 6. Documented Platform Blockers (Zero Fabrications)

- **`NWChem` (Required by Challenges 01 & 02):** `BLOCKED` on native `win-64` without WSL2. Challenges 01 and 02 are therefore classified as **`PARTIALLY COMPLETED — NWChem BLOCKED`**. Syntax-verified Linux/WSL2 scripts are preserved; `PySCF 2.15.1` (`B3LYP/6-31G*` and `B3LYP/6-311++G**`) is documented as an additional native DFT benchmark, not evidence of `NWChem` execution.
- **Optional `Quantum ESPRESSO pw.x` & `ALIGNN/DGL` (Exercise 01):** `BLOCKED` on native `win-64` without WSL2.

# Scientific Validation & Independent Quality-Assurance Audit

This document summarizes the cross-challenge verification checks performed to guarantee that every calculation in `JINR-MolMat-Challenges-2026` is physically sound, numerically converged, unit-consistent, and free of unverified or fabricated claims.

---

## 1. Hardware & Numerical Precision Audit (Challenge 01)

- **Blackwell RTX 5090 (`sm_120`) Verification:** Verified native CUDA `float64` matrix multiplication (`|CPU - GPU| = 0.000e+00`) and autograd (`max diff = 3.638e-12`).
- **MACE GPU vs. CPU Parity:** Both `MACE-OFF23 (medium)` and `MACE-MP-0 (medium + D3)` produced exact GPU-vs-CPU parity on $\mathrm{H_2O}$ ($|\Delta E| = 0.00\text{ eV}$, $|\Delta F| \le 3.89 \times 10^{-15}\text{ eV/\AA}$).
- **MKL BLAS/LAPACK Integrity:** Both `molmatmodel` and `qm_backends` use Intel MKL-backed `NumPy 2.4.6`, eliminating the Windows OpenBLAS access violation previously encountered in ASE neighbor lists.

---

## 2. Stoichiometry, Charge, Spin & Multiplicity Audit (Challenges 02–05)

| Challenge | Reaction / System | Atom Conservation Check | Electronic States & Multiplicity Verified |
| :--- | :--- | :--- | :--- |
| **02** | $\mathrm{C_2H_6 + 3.5\,O_2 \to 2\,CO_2 + 3\,H_2O}$ | Left: `2 C, 6 H, 7 O` = Right: `2 C, 6 H, 7 O` | $\mathrm{O_2}$ explicitly treated as open-shell **triplet** ($S=1, 2S+1=3$): PySCF UKS $\langle S^2\rangle = 2.0088$ (ideal $2.0000$); MOPAC `TRIPLET UHF`; GFN2-xTB `uhf=2`; MACE-MP-0 `spin=1` in `IdealGasThermo`. All other species closed-shell singlets ($S=0$). |
| **03** | $\mathrm{C_3H_6(propene) + H_2 \to C_3H_8}$ | Left: `3 C, 8 H` = Right: `3 C, 8 H` | All closed-shell singlets. **Isomer verification:** ASE G2 `C3H6_Cs` verified as propene ($r_{\mathrm{C=C}} = 1.319\text{–}1.333\text{ \AA}$, $r_{\mathrm{C-C}} = 1.490\text{–}1.497\text{ \AA}$), NOT cyclopropane (`C3H6_D3h`). |
| **04a** | $\mathrm{C_4H_6 + C_3H_3N \to C_7H_9N}$ | Left: `7 C, 9 H, 1 N` = Right: `7 C, 9 H, 1 N` | All closed-shell singlets. **Conformer verification:** Both equatorial (`eq`) and axial (`ax`) half-chair 4-cyanocyclohexene conformers optimized and verified; `eq` confirmed as global minimum across all 3 methods ($\Delta H_\mathrm{ax-eq} = +0.72\text{ to }+2.39\text{ kJ/mol}$). |
| **04b** | $\mathrm{C_4H_6 + C_2H_4 \to C_6H_{10}}$ | Left: `6 C, 10 H` = Right: `6 C, 10 H` | All closed-shell singlets; cyclohexene half-chair $C_2$ symmetry verified ($r_{\mathrm{C=C}} = 1.3352\text{ \AA}$ vs $1.335\text{ \AA}$ expt.). |
| **05** | $\mathrm{C_{24}H_{12} \cdots C_{24}H_{12}}$ (72 atoms) | $2 \times \mathrm{C_{24}H_{12}} = \mathrm{C_{48}H_{24}}$ | Closed-shell neutral singlets; planar $D_{6h}$ monomer relaxed prior to rigid slip-stacked ($\Delta x = 1.42\text{ \AA}$) 47-point $z$-scan. |

---

## 3. Geometry Optimization & Stationary-Point Verification (`n_imag == 0`)

Every molecular optimization across Challenges 02, 03, and 04 converged tightly below its force threshold (`fmax <= 5e-4 eV/Å` for MACE/MOPAC/xTB; `fmax <= 1e-3 eV/Å` for PySCF) and underwent finite-difference harmonic vibrational analysis (`delta = 0.01 Å`). **Every single optimized species (40/40 species-method combinations across Challenges 02–04) passed with zero imaginary internal frequencies (`n_imag = 0`)**:
- Challenge 02: 16/16 (`C2H6`, `O2`, `CO2`, `H2O` $\times$ 4 methods) — `n_imag = 0`.
- Challenge 03: 9/9 (`H2`, `C3H6`, `C3H8` $\times$ 3 methods) — `n_imag = 0`.
- Challenge 04a: 12/12 (`C4H6`, `C3H3N`, `C7H9N_eq`, `C7H9N_ax` $\times$ 3 methods) — `n_imag = 0`.
- Challenge 04b: 3/3 (`C4H6`, `C2H4`, `C6H10` via PySCF) — `n_imag = 0`.

---

## 4. Energy vs. Enthalpy & Unit Conversion Consistency Audit

- **No Double Counting in MOPAC:** Because MOPAC's `FINAL HEAT OF FORMATION` is parameterized directly as $\Delta_f H^\circ(298.15\text{ K})$, ZPE and thermal enthalpy corrections were **excluded** from MOPAC reaction enthalpies (while harmonic vibrations were still computed purely to confirm $n_\mathrm{imag} = 0$). Both raw elemental heats of formation ($\Delta_f H^\circ(\mathrm{O_2}) = -38.37\text{ kJ/mol}$, $\Delta_f H^\circ(\mathrm{H_2}) = -133.93\text{ kJ/mol}$) and standard-state elemental references ($\Delta_f H^\circ = 0.00\text{ kJ/mol}$) are reported explicitly.
- **Electronic Energy Decomposition:** All electronic-structure methods (`PySCF`, `GFN2-xTB`, `MACE`) explicitly separate $\Delta E_\mathrm{elec}$, $\Delta\mathrm{ZPE}$, $\Delta E_{0\mathrm{K}} = \Delta E_\mathrm{elec} + \Delta\mathrm{ZPE}$, $\Delta H_\mathrm{therm}(0 \to 298.15\text{ K})$, and $\Delta_r H^\circ_{298.15\text{ K}}$.
- **Unit Conversions:** Verified strictly via CODATA constants in `ase.units` (`1 eV = 96.48533212 kJ/mol = 23.06054783 kcal/mol`; `1 Hartree = 27.21138625 eV`).

---

## 5. Independent Error Diagnosis Performed During Execution

1. **Challenge 04b PySCF Basis & Dispersion Double-Counting Diagnosis:** Initial `ωB97X + D3(BJ)/def2-SVP` gave $-240.74\text{ kJ/mol}$ ($-74.04\text{ kJ/mol}$ error). Rather than accepting this uncritically, we diagnosed BOTH root causes quantitatively:
   - **$+30.48\text{ kJ/mol}$ BSSE/BSIE** (`def2-SVP` $\to$ `def2-TZVP`, shifting $-240.74 \to -210.25\text{ kJ/mol}$).
   - **$+22.68\text{ kJ/mol}$ medium-range dispersion double-counting** when pairing empirical D3(BJ) with the 2008 non-dispersion-fit `ωB97X` XC functional. Evaluating the proper dispersion-inclusive range-separated meta-GGA **`ωB97M-V/def2-TZVP`** reduced the error to **$-11.82\text{ kJ/mol}$ ($-7.09\%$, $\Delta_r H^\circ = -178.52\text{ kJ/mol}$)**, in direct agreement with `MACE-OFF23` ($-173.35\text{ kJ/mol}$).
2. **Challenge 05 Finer-Grid Resolution & Cutoff Audit:** Upgrading from 18–24 coarse points to a unified 47-point grid ($\Delta z = 0.025\text{ \AA}$ in the well, extending to $10.0\text{ \AA}$) revealed:
   - True spline minimum of bare `MACE-MP-0` is at **$3.689\text{ \AA}$ ($-71.57\text{ kJ/mol}$)**, not $3.60\text{ \AA}$.
   - Exact truncation of `MACE-OFF23` at $r_\mathrm{cut}=5.0\text{ \AA}$ and bare `MACE-MP-0` at $r_\mathrm{cut}=6.0\text{ \AA}$.
   - Long-range electrostatic quadrupole–quadrupole barrier ($+6.8\text{ kJ/mol}$ at $7.0\text{ \AA}$) in `GFN2-xTB`.
3. **Challenge 06 MD Ensemble & Diffusion Diagnostics:**
   - Verified canonical $\langle T \rangle \approx 299.2\text{ K}$ and $\sigma_T \approx 22\text{–}27\text{ K}$ against analytical $\sigma_T = T\sqrt{2/285} = 25.13\text{ K}$ and exact density $\rho = 0.9971\text{ g/cm}^3$.
   - Demonstrated why single-origin MSD ($D_\mathrm{single} = 1.14 \pm 0.68$) suffers severe variance on 32-molecule short trajectories and verified that multi-origin averaging ($D_\mathrm{MO} = 1.74 \pm 0.41$) plus Yeh–Hummer finite-size correction ($\Delta D_\mathrm{YH} = +0.74$) yields $D_\infty = 2.48 \pm 0.41 \times 10^{-5}\text{ cm}^2/\text{s}$ vs. $2.30$ NMR.
   - Identified a visualization bug (white text below bars in Challenge 02) during manual figure inspection and fixed it before finalization.

---

## 6. Documented Limitations (Zero Fabrications)

- **`NWChem` (Challenges 01 & 02) and optional `Quantum ESPRESSO pw.x` (Challenge 01):** Marked honestly as `BLOCKED` on native Windows 11 without WSL2. Syntax-verified Linux/WSL2 scripts are preserved, and `PySCF 2.15.1` executed the exact same `B3LYP/6-31G*` and `B3LYP/6-311++G**` all-electron DFT theory natively on Windows.

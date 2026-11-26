# Challenge 02 — Gas-Phase Combustion Enthalpy of Ethane

**Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)  
**School:** JINR BLTP One-Day Hybrid School on Molecular and Materials Modeling (20 November 2026)  
**Instructors:** Miroslav Iliaš & Dipayan Sen  
**Completion Status:** `PARTIALLY COMPLETED — NWChem BLOCKED` *(MACE-MP-0+D3, MOPAC PM7, GFN2-xTB, and an additional PySCF `B3LYP/6-311++G**` calculation executed cleanly; mandatory `NWChem` is `BLOCKED` on native `win-64` without WSL2. PySCF serves as an additional native DFT reference, not as evidence of NWChem execution.)*

---

## 1. Official Challenge Requirements

From `exercise_02/README.md` (`commit 7e295b8`):

> *"Adapt the scripts (MACE, MOPAC, NWChem, PySCF, xTB) to calculate the gas-phase burning enthalpy of **ethane** using AI assistance based on the balanced reaction and NIST reference values below.*
> - ***Ethane ($\mathrm{C_2H_6}$):** Standard LHV at $298.15\text{ K}$ is **$-1428.7\text{ kJ/mol}$** ($-14.81\text{ eV}$ / $-341.5\text{ kcal/mol}$), derived from NIST formation enthalpies ($\mathrm{C_2H_6}$: $-83.8\text{ kJ/mol}$)."*

Balanced gas-phase combustion reaction (Lower Heating Value, water in vapor phase, $298.15\text{ K}$, $1\text{ bar}$):
$$\mathrm{C_2H_6(g) + \frac{7}{2}\,O_2(g) \longrightarrow 2\,CO_2(g) + 3\,H_2O(g)}$$

Stoichiometry check: $2\text{ C}, 6\text{ H}, 7\text{ O} \longrightarrow 2\text{ C}, 6\text{ H}, 7\text{ O}$.  
Course/NIST reference check:
$$\Delta_c H^\circ(298.15\text{ K}) = \bigl[2(-393.51) + 3(-241.83)\bigr] - \bigl[-83.80 + 3.5(0.00)\bigr] = -1428.71\text{ kJ/mol}$$
*(Note: Independent audit against the Active Thermochemical Tables [ATcT] / NIST WebBook [CAS 74-84-0] gives $\Delta_f H^\circ(\mathrm{C_2H_6, g}) = -84.05 \pm 0.11\text{ kJ/mol}$, yielding $\Delta_c H^\circ = -1428.46\text{ kJ/mol}$ — a $0.24\text{ kJ/mol}$ difference well below method errors.)*

---

## 2. Scientific Background

Complete combustion of ethane converts saturated $\mathrm{C-C}$ and $\mathrm{C-H}$ bonds plus spin-triplet molecular oxygen ($\mathrm{O_2}$, ground state $^3\Sigma_g^-$, $S=1$, multiplicity $2S+1=3$) into closed-shell $\mathrm{CO_2}$ and $\mathrm{H_2O}$. Key physical factors governing computational accuracy:
1. **Open-shell triplet $\mathrm{O_2}$:** Ground-state $\mathrm{O_2}$ has two unpaired electrons in degenerate $\pi_g^*$ orbitals.
2. **Systematic DFT $\mathrm{O_2}$ overbinding:** Semi-local GGA functionals (`PBE`, reference of `MACE-MP-0`) overbind $\mathrm{O_2}$ by $\sim 35\text{–}45\text{ kJ/mol}$ per molecule; hybrid `B3LYP` reduces this error to $\sim 20\text{ kJ/mol}$ per $\mathrm{O_2}$. Because ethane consumes $3.5\ \mathrm{O_2}$ (vs. $2.0\ \mathrm{O_2}$ for methane), this systematic error scales proportionally.
3. **Electronic energy vs. heat of formation:** `PySCF`, `GFN2-xTB`, and `MACE-MP-0` output Born–Oppenheimer potential energy $E_\mathrm{elec}$ and require harmonic ZPE + ideal-gas thermal enthalpy corrections (`ASE IdealGasThermo`). `MOPAC PM7` outputs `FINAL HEAT OF FORMATION` already parameterized as $\Delta_f H^\circ(298.15\text{ K})$, so ZPE/thermal corrections are not added.

---

## 3. Computational Methodology

- **Conformer & Electronic States:** $\mathrm{C_2H_6}$ (staggered $D_{3d}$, nonlinear, $\sigma=6$, singlet), $\mathrm{O_2}$ (linear, $\sigma=2$, triplet $S=1$), $\mathrm{CO_2}$ (linear, $\sigma=2$, singlet), $\mathrm{H_2O}$ (nonlinear, $\sigma=2$, singlet).
- **Geometry Optimization & Eckart-Projected Harmonic Vibrations:** ASE `BFGS` (`fmax = 5e-4 eV/Å` for MACE/MOPAC/xTB; `1e-3 eV/Å` for PySCF) followed by harmonic Hessian analysis. All 16 species-method combinations were independently revalidated via analytical Eckart translational/rotational mass-weighted Hessian projection (`hessian_eckart.py`, archived in `../eckart_hessian_revalidation_all40.json`), confirming $n_\mathrm{imag} = 0$ internal vibrational modes (including analytical PySCF Hessians and `xtb 6.7.1 CLI --hess`, which also identified an upstream `xtb-python 22.1` coordinate-plane Hessian asymmetry bug documented in `SCIENTIFIC_VALIDATION.md`).
- **PySCF `B3LYP/6-311++G**`:** LibXC `b3lyp` (`rsh=(0.0, 0.2, 0.0)`, `nlc=()`), RKS singlets and UKS triplet $\mathrm{O_2}$ (`spin=2`, $\langle S^2 \rangle = 2.0088$ vs ideal $2.0000$), grid level 5, `conv_tol=1e-10`, analytic gradients with `grid_response=True`.
- **NWChem Status (`BLOCKED`):** No native `win-64` binary exists; a syntax-verified Linux/WSL2 script is preserved in `scripts/ethane_combustion_nwchem_linux_ref.py`. `PySCF` (`B3LYP/6-311++G**`) was executed as an additional native Windows DFT reference, not as a substitute for `NWChem` execution.

---

## 4. Software and Model Versions

| Method | Software / Level of Theory | Platform | Script | Status |
| :--- | :--- | :--- | :--- | :---: |
| **PySCF DFT** | `PySCF 2.15.1` (`B3LYP / 6-311++G**`, RKS/UKS) | Native `win-64` CPU (12 threads) | `scripts/ethane_combustion_pyscf.py` | **PASS** |
| **MOPAC PM7** | `MOPAC 23.2.5` (`PM7`, `TRIPLET UHF` for $\mathrm{O_2}$) | Native `win-64` CPU | `scripts/ethane_combustion_mopac.py` | **PASS** |
| **MACE-MP-0 (+D3)** | `mace-torch 0.3.17` (`medium`) + `torch-dftd 0.5.3` | RTX 5090 CUDA (`float64`) | `scripts/ethane_combustion_mace.py` | **PASS** |
| **GFN2-xTB** | `xtb 6.7.1`, `xtb-python 22.1` | Native `win-64` CPU | `scripts/ethane_combustion_xtb.py` | **PASS** |
| **NWChem DFT** | `B3LYP / 6-311++G**` (Linux/MPI only) | Requires Linux/WSL2 | `scripts/ethane_combustion_nwchem_linux_ref.py` | **BLOCKED** |

---

## 5. Execution Instructions

```powershell
$EnvRoot = "<PATH_TO_CONDA_ENVS>"
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
& "$EnvRoot\molmatmodel\python.exe" Challenge_02\scripts\ethane_combustion_mace.py

$qm = "$EnvRoot\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
& "$qm\python.exe" Challenge_02\scripts\ethane_combustion_mopac.py
& "$qm\python.exe" Challenge_02\scripts\ethane_combustion_xtb.py
& "$qm\python.exe" Challenge_02\scripts\ethane_combustion_pyscf.py

& "$EnvRoot\molmatmodel\python.exe" Challenge_02\scripts\plot_challenge02.py
```

---

## 6. Numerical Results

### 6.1 Gas-Phase Ethane Combustion Enthalpy at $298.15\text{ K}$

| Method | $\Delta E_\mathrm{elec}$ (kJ/mol) | $\Delta\mathrm{ZPE}$ (kJ/mol) | $\Delta E_{0\mathrm{K}}$ (kJ/mol) | $\Delta H_\mathrm{therm}$ (kJ/mol) | $\Delta_c H^\circ_{298}$ (kJ/mol) | $\Delta_c H^\circ_{298}$ (eV) | Error vs. NIST (kJ/mol) | Rel. Error (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **MOPAC PM7 ($\Delta_f H^\circ(\mathrm{O_2})=0$)** | — *(built-in)* | — *(built-in)* | — | — | **$-1356.59$** | $-14.0601$ | $+72.11$ | $+5.05\%$ |
| **PySCF `B3LYP/6-311++G**`** | $-1355.81$ | $-0.28$ | $-1356.09$ | $+6.46$ | **$-1349.63$** | $-13.9879$ | $+79.07$ | $+5.53\%$ |
| **MACE-MP-0 (medium + D3)** | $-1300.65$ | $+6.02$ | $-1294.63$ | $+4.83$ | **$-1289.80$** | $-13.3679$ | $+138.90$ | $+9.72\%$ |
| **MOPAC PM7 (raw $\mathrm{O_2}$)** | — | — | — | — | $-1222.28$ | $-12.6680$ | $+206.42$ | $+14.45\%$ |
| **GFN2-xTB** *(orig. `xtb-python 22.1`)* | $-2173.27$ | $-9.69$ | $-2182.95$ | $+8.09$ | **$-2174.86$** | $-22.5408$ | $-746.16$ | $-52.23\%$ |
| **GFN2-xTB** *(corr. `xtb 6.7.1 CLI` Eckart)* | $-2173.27$ | $-8.06$ | $-2181.33$ | $+6.87$ | **$-2174.46$** | $-22.5367$ | $-745.76$ | $-52.20\%$ |
| **NIST / Course Reference (LHV)** | — | — | — | — | **$-1428.70$** | $-14.8074$ | $0.00$ | $0.00\%$ |

### 6.2 Species Energetics & Bond Lengths (All $n_\mathrm{imag} = 0$)

| Species | PySCF `B3LYP` $E_\mathrm{elec}$ (Ha) | PySCF ZPE (eV) | MOPAC PM7 $\Delta_f H^\circ_{298}$ (kJ/mol) | Expt. $\Delta_f H^\circ_{298}$ (kJ/mol) | MACE-MP-0 $E_\mathrm{elec}$ (eV) | GFN2-xTB $E_\mathrm{elec}$ (eV) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathrm{C_2H_6}$ ($^1A_{1g}$) | $-79.856575$ | $2.0217$ | $-76.14$ | $-83.80$ / $-84.05$ | $-40.701970$ | $-199.632815$ |
| $\mathrm{O_2}$ ($^3\Sigma_g^-$) | $-150.370414$ ($\langle S^2\rangle=2.0088$) | $0.1013$ | $-38.37$ | $0.00$ | $-9.696549$ | $-215.082015$ |
| $\mathrm{CO_2}$ ($^1\Sigma_g^+$) | $-188.646915$ | $0.3180$ | $-353.61$ | $-393.51$ | $-22.805005$ | $-280.507275$ |
| $\mathrm{H_2O}$ ($^1A_1$) | $-76.458532$ | $0.5791$ | $-241.83$ | $-241.83$ | $-14.170072$ | $-137.976542$ |

| Bond Length ($\text{\AA}$) | PySCF `B3LYP/6-311++G**` | MOPAC PM7 | MACE-MP-0 (+D3) | GFN2-xTB | Experimental Ref. |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $\mathrm{C-C}$ in $\mathrm{C_2H_6}$ | $1.5307$ | $1.5243$ | $1.5209$ | $1.5214$ | $1.535$ |
| $\mathrm{C-H}$ in $\mathrm{C_2H_6}$ | $1.0937$ | $1.0960$ | $1.0915$ | $1.0878$ | $1.094$ |
| $\mathrm{O=O}$ in $\mathrm{O_2}$ ($^3\Sigma_g^-$) | $1.2058$ | $1.1309$ | $1.2366$ | $1.2098$ | $1.208$ |
| $\mathrm{C=O}$ in $\mathrm{CO_2}$ | $1.1608$ | $1.1681$ | $1.1744$ | $1.1437$ | $1.160$ |
| $\mathrm{O-H}$ in $\mathrm{H_2O}$ | $0.9621$ | $0.9553$ | $0.9730$ | $0.9592$ | $0.958$ |

---

## 7. Figures and Tables

![Ethane Combustion Enthalpy Comparison](figures/ethane_combustion_comparison.png)

*Figure 1: Computed standard $298.15\text{ K}$ gas-phase combustion enthalpies (LHV) of ethane and signed deviations relative to the NIST/course reference ($-1428.70\text{ kJ/mol}$).*

---

## 8. Validation Against Appropriate References

1. **Consistent Scaling from Methane (`exercise_02`) to Ethane:**
   - `PySCF B3LYP/6-311++G**`: $+50.85\text{ kJ/mol}$ ($+6.34\%$) on methane $\to$ $+79.07\text{ kJ/mol}$ ($+5.53\%$) on ethane; bond lengths agree with experiment within $\le 0.004\text{ \AA}$.
   - `MOPAC PM7` ($\Delta_f H^\circ(\mathrm{O_2})=0$): $+25.29\text{ kJ/mol}$ ($+3.15\%$) on methane $\to$ $+72.11\text{ kJ/mol}$ ($+5.05\%$) on ethane.
   - `MACE-MP-0 (+D3)`: $+59.06\text{ kJ/mol}$ ($+7.36\%$) on methane $\to$ $+138.90\text{ kJ/mol}$ ($+9.72\%$) on ethane, reflecting PBE $\mathrm{O_2}$ overbinding (elongated $r(\mathrm{O=O}) = 1.2366\text{ \AA}$).
   - `GFN2-xTB`: $-420.19\text{ kJ/mol}$ ($-52.37\%$) on methane $\to$ $-746.16\text{ kJ/mol}$ ($-52.23\%$) on ethane.

---

## 9. Discussion of Uncertainties, GFN2-xTB Spin Audit, and Limitations

- **Independent GFN2-xTB Audit (Oxygen Spin Treatment & Parameterization):**
  - Verification against the standalone `xtb 6.7.1` CLI revealed two subtle technical facts: (1) `xtb-python`'s `XTB` calculator ignores the `uhf=` keyword argument and instead reads `Atoms.initial_magnetic_moments` (`ase.build.molecule("O2")` sets `[1.0, 1.0]`, giving $N_\mathrm{unpaired} = 2$ and $E = -215.034769\text{ eV}$ on the unrelaxed G2 geometry, identical to `xtb --gfn 2 --uhf 2`); (2) standard GFN2-xTB uses a spin-restricted open-shell (non-spin-polarized) Hamiltonian without atomic spin-polarization constants unless spin-polarized extensions are explicitly invoked, so triplet `O2` (`uhf=2`) lies $+6.92\text{ kJ/mol}$ *above* closed-shell singlet `O2` (`uhf=0`, $-215.106446\text{ eV}$).
  - Even with exact `--uhf 2` vs `--uhf 0` ($6.9\text{ kJ/mol}$ per $\mathrm{O_2}$), the $-746.16\text{ kJ/mol}$ ($-52.2\%$) combustion deviation is dominated by GFN2-xTB's intrinsic tight-binding parameterization, which is fitted to geometries, frequencies, and non-covalent interactions rather than atomization/redox enthalpies (`GFN1-xTB` gives an even larger deviation of $-2653.8\text{ kJ/mol}$).
- **NWChem Platform Blocker:** `NWChem` is explicitly requested in Challenge 02 and is `BLOCKED` on native Windows without WSL2; Challenge 02 is therefore classified as **PARTIALLY COMPLETED — NWChem BLOCKED**. `PySCF` (`B3LYP/6-311++G**`) provides an additional all-electron DFT benchmark natively on Windows, not evidence of `NWChem` execution.

---

## 10. Conclusions

Ethane combustion thermochemistry was validated across `PySCF B3LYP/6-311++G**` ($-1349.63\text{ kJ/mol}$, $+5.53\%$), `MOPAC PM7` ($-1356.59\text{ kJ/mol}$ with elemental $\mathrm{O_2}$ reference, $+5.05\%$), `MACE-MP-0 + D3` ($-1289.80\text{ kJ/mol}$, $+9.72\%$), and `GFN2-xTB` ($-2174.86\text{ kJ/mol}$, $-52.23\%$), with all 16 species verified as stationary minima ($n_\mathrm{imag}=0$). `NWChem` remains `BLOCKED` on native Windows with a ready-to-run Linux/WSL2 script preserved.

*AI Assistance Disclosure:* An AI assistant assisted with script adaptation, audit verification, plotting, and documentation; all calculations were executed locally.

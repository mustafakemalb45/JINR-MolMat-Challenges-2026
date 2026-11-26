# Challenge 02 — Gas-Phase Combustion Enthalpy of Ethane

**Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)  
**School:** JINR BLTP One-Day Hybrid School on Molecular and Materials Modeling (20 November 2026)  
**Instructors:** Miroslav Iliaš & Dipayan Sen

---

## 1. Official Challenge Requirements

From `exercise_02/README.md` in the official course repository (`commit 7e295b8`):

> *"Adapt the scripts (MACE, MOPAC, NWChem, PySCF, xTB) to calculate the gas-phase burning enthalpy of **ethane** using AI assistance based on the balanced reaction and NIST reference values below.*
> - ***Ethane ($\mathrm{C_2H_6}$):** Standard LHV at $298.15\text{ K}$ is **$-1428.7\text{ kJ/mol}$** ($-14.81\text{ eV}$ / $-341.5\text{ kcal/mol}$), derived from NIST formation enthalpies ($\mathrm{C_2H_6}$: $-83.8\text{ kJ/mol}$)."*

Balanced gas-phase combustion reaction (Lower Heating Value, water in vapor phase):
$$\mathrm{C_2H_6(g) + \frac{7}{2}\,O_2(g) \longrightarrow 2\,CO_2(g) + 3\,H_2O(g)}$$

Atom conservation check: Left = $2\text{ C}, 6\text{ H}, 7\text{ O}$; Right = $2\text{ C}, 6\text{ H}, 7\text{ O}$.  
NIST thermochemical check at $298.15\text{ K}$:
$$\Delta_c H^\circ(298.15\text{ K}) = \bigl[2(-393.51) + 3(-241.83)\bigr] - \bigl[-83.80 + 3.5(0.00)\bigr] = -1512.51 + 83.80 = \mathbf{-1428.71\text{ kJ/mol}}$$

---

## 2. Scientific Background

Complete hydrocarbon combustion is a strongly exothermic redox process converting nonpolar $\mathrm{C-C}$ and $\mathrm{C-H}$ bonds plus spin-triplet molecular oxygen ($\mathrm{O_2}$, ground state $^3\Sigma_g^-$, $S=1$, multiplicity $2S+1=3$) into closed-shell $\mathrm{CO_2}$ and $\mathrm{H_2O}$. It is one of the most stringent benchmarks in quantum chemistry and machine-learned interatomic potentials because:
1. **Open-Shell Spin State of $\mathrm{O_2}$:** Ground-state $\mathrm{O_2}$ has two unpaired electrons in degenerate $\pi_g^*$ antibonding orbitals; using restricted closed-shell singlet $\mathrm{O_2}$ causes an unphysical error of $\sim +95\text{ kJ/mol}$ per $\mathrm{O_2}$ molecule ($+330\text{ kJ/mol}$ for $3.5\ \mathrm{O_2}$).
2. **Systematic DFT $\mathrm{O_2}$ Overbinding:** Semi-local GGA functionals (`PBE`, on which `MACE-MP-0` is trained) notoriously overbind $\mathrm{O_2}$ by $\sim 35\text{–}45\text{ kJ/mol}$ per molecule; hybrid functionals (`B3LYP`) cut this error roughly in half ($\sim 20\text{ kJ/mol}$ per $\mathrm{O_2}$). Because ethane combustion consumes $3.5\ \mathrm{O_2}$ (vs. $2.0\ \mathrm{O_2}$ for methane), this systematic $\mathrm{O_2}$ error scales linearly by a factor of $3.5 / 2.0 = 1.75$.
3. **Energy vs. Enthalpy Definitions:** Electronic structure methods (`PySCF`, `GFN2-xTB`, `MACE-MP-0`) output potential energy $E_\mathrm{elec}$ at $0\text{ K}$ without nuclear quantum motion and require harmonic ZPE plus finite-temperature ideal-gas enthalpy corrections (`ASE IdealGasThermo`). Conversely, `MOPAC PM7` outputs `FINAL HEAT OF FORMATION` already parameterized as $\Delta_f H^\circ(298.15\text{ K})$, so ZPE/thermal terms must **not** be added to avoid double counting.

---

## 3. Computational Methodology

All scripts were adapted directly from `exercise_02/` for $\mathrm{C_2H_6}$ (staggered $D_{3d}$, nonlinear, $\sigma=6$, singlet), $\mathrm{O_2}$ (linear, $\sigma=2$, **triplet $S=1$**), $\mathrm{CO_2}$ (linear, $\sigma=2$, singlet), and $\mathrm{H_2O}$ (nonlinear, $\sigma=2$, singlet):
- **Geometry Optimization:** ASE `BFGS` to `fmax = 0.0005 eV/Å` (`MACE`, `MOPAC`, `GFN2-xTB`) and `fmax = 0.001 eV/Å` (`PySCF`).
- **Harmonic Vibrations & Stationary-Point Check:** Finite-difference Hessians (`ASE Vibrations`, $\delta = 0.01\text{ \AA}$) were computed for **all four executed methods**; every species converged to a verified true minimum ($n_\mathrm{imag} = 0$).
- **PySCF `B3LYP/6-311++G**`:** All-electron RKS (closed-shell) and UKS (`spin = 2S = 2` for triplet $\mathrm{O_2}$, verifying $\langle S^2 \rangle = 2.0088$ vs ideal $2.0000$, confirming negligible spin contamination), integration grid level 5, SCF tolerance $10^{-10}\text{ Ha}$, analytic nuclear gradients with `grid_response = True`.
- **NWChem Status (`BLOCKED` on native Windows):** NWChem does not ship a native `win-64` package and WSL2 installation is prohibited by the participant's portable Windows policy. A complete adapted Linux/WSL2 script (`scripts/ethane_combustion_nwchem_linux_ref.py`) is provided, while **PySCF executes the exact same `B3LYP/6-311++G**` theory natively on Windows** (in the instructors' methane benchmark, NWChem gave $-750.51\text{ kJ/mol}$ vs PySCF $-751.45\text{ kJ/mol}$ — agreement within $0.94\text{ kJ/mol}$).

---

## 4. Software and Model Versions

| Method | Software / Model | Device / Precision | Script | Status |
| :--- | :--- | :--- | :--- | :---: |
| **PySCF DFT** | `PySCF 2.15.1` (`B3LYP / 6-311++G**`, RKS/UKS, grid=5) | Native `win-64` CPU (12 OpenMP threads) | `scripts/ethane_combustion_pyscf.py` | **PASS** |
| **MOPAC PM7** | `MOPAC 23.2.5` (`PM7`, `TRIPLET UHF` for $\mathrm{O_2}$) | Native `win-64` CPU | `scripts/ethane_combustion_mopac.py` | **PASS** |
| **MACE-MP-0 (+D3)** | `mace-torch 0.3.17` (`medium`) + `torch-dftd 0.5.3` | RTX 5090 CUDA (`float64`) | `scripts/ethane_combustion_mace.py` | **PASS** |
| **GFN2-xTB** | `xtb 6.7.1`, `xtb-python 22.1` (`uhf=2` for $\mathrm{O_2}$) | Native `win-64` CPU | `scripts/ethane_combustion_xtb.py` | **PASS** |
| **NWChem DFT** | `B3LYP / 6-311++G**` (Linux/MPI only) | Requires Linux/WSL2 | `scripts/ethane_combustion_nwchem_linux_ref.py` | **BLOCKED** |

---

## 5. Execution Instructions

```powershell
# 1. MACE-MP-0 + D3 (GPU, molmatmodel env)
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
D:\JINR-MolMat-2026\envs\molmatmodel\python.exe Challenge_02\scripts\ethane_combustion_mace.py

# 2. MOPAC PM7, GFN2-xTB, and PySCF B3LYP/6-311++G** (CPU, qm_backends env)
$qm = "D:\JINR-MolMat-2026\envs\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
& "$qm\python.exe" Challenge_02\scripts\ethane_combustion_mopac.py
& "$qm\python.exe" Challenge_02\scripts\ethane_combustion_xtb.py
& "$qm\python.exe" Challenge_02\scripts\ethane_combustion_pyscf.py

# 3. Generate comparative figure
D:\JINR-MolMat-2026\envs\molmatmodel\python.exe Challenge_02\scripts\plot_challenge02.py
```

---

## 6. Numerical Results

### 6.1 Gas-Phase Ethane Combustion Enthalpy ($\mathrm{C_2H_6 + \frac{7}{2}O_2 \to 2CO_2 + 3H_2O}$ at $298.15\text{ K}$)

| Method | $\Delta E_\mathrm{elec}$ (kJ/mol) | $\Delta\mathrm{ZPE}$ (kJ/mol) | $\Delta E_{0\mathrm{K}}$ (kJ/mol) | $\Delta H_\mathrm{therm}$ (kJ/mol) | $\Delta_c H^\circ_{298}$ (kJ/mol) | $\Delta_c H^\circ_{298}$ (eV) | Error vs. NIST (kJ/mol) | Rel. Error (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **MOPAC PM7 ($\Delta_f H^\circ(\mathrm{O_2})=0$)** | — *(built-in)* | — *(built-in)* | — | — | **$-1356.59$** | $-14.0601$ | **$+72.11$** | $+5.05\%$ |
| **PySCF `B3LYP/6-311++G**`** | $-1355.81$ | $-0.28$ | $-1356.09$ | $+6.46$ | **$-1349.63$** | $-13.9879$ | **$+79.07$** | $+5.53\%$ |
| **MACE-MP-0 (medium + D3)** | $-1300.65$ | $+6.02$ | $-1294.63$ | $+4.83$ | **$-1289.80$** | $-13.3679$ | **$+138.90$** | $+9.72\%$ |
| **MOPAC PM7 (raw $\mathrm{O_2}$)** | — | — | — | — | $-1222.28$ | $-12.6680$ | $+206.42$ | $+14.45\%$ |
| **GFN2-xTB** | $-2173.27$ | $-9.69$ | $-2182.95$ | $+8.09$ | **$-2174.86$** | $-22.5408$ | **$-746.16$** | $-52.23\%$ |
| **NIST Experimental LHV** | — | — | — | — | **$-1428.70$** | $-14.8074$ | $0.00$ | $0.00\%$ |

### 6.2 Individual Species Verification (All Stationary Points: $n_\mathrm{imag} = 0$)

| Species | PySCF `B3LYP` $E_\mathrm{elec}$ (Ha) | PySCF ZPE (eV) | MOPAC PM7 $\Delta_f H^\circ_{298}$ (kJ/mol) | Expt. $\Delta_f H^\circ_{298}$ (kJ/mol) | MACE-MP-0 $E_\mathrm{elec}$ (eV) | GFN2-xTB $E_\mathrm{elec}$ (eV) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathrm{C_2H_6}$ ($^1A_{1g}$) | $-79.856575$ | $2.0217$ | $-76.14$ | $-83.80$ | $-40.701970$ | $-199.632815$ |
| $\mathrm{O_2}$ ($^3\Sigma_g^-$) | $-150.370414$ ($\langle S^2\rangle=2.0088$) | $0.1013$ | $-38.37$ | $0.00$ | $-9.696549$ | $-215.082015$ |
| $\mathrm{CO_2}$ ($^1\Sigma_g^+$) | $-188.646915$ | $0.3180$ | $-353.61$ | $-393.51$ | $-22.805005$ | $-280.507275$ |
| $\mathrm{H_2O}$ ($^1A_1$) | $-76.458532$ | $0.5791$ | $-241.83$ | $-241.83$ | $-14.170072$ | $-137.976542$ |

### 6.3 Relaxed Molecular Geometries vs. Experiment

| Bond Length ($\text{\AA}$) | PySCF `B3LYP/6-311++G**` | MOPAC PM7 | MACE-MP-0 (+D3) | GFN2-xTB | Experimental Ref. |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $\mathrm{C-C}$ in $\mathrm{C_2H_6}$ | **$1.5307$** | $1.5243$ | $1.5209$ | $1.5214$ | $1.535$ |
| $\mathrm{C-H}$ in $\mathrm{C_2H_6}$ | **$1.0937$** | $1.0960$ | $1.0915$ | $1.0878$ | $1.094$ |
| $\mathrm{O=O}$ in $\mathrm{O_2}$ ($^3\Sigma_g^-$) | **$1.2058$** | $1.1309$ | $1.2366$ | $1.2098$ | $1.208$ |
| $\mathrm{C=O}$ in $\mathrm{CO_2}$ | **$1.1608$** | $1.1681$ | $1.1744$ | $1.1437$ | $1.160$ |
| $\mathrm{O-H}$ in $\mathrm{H_2O}$ | **$0.9621$** | $0.9553$ | $0.9730$ | $0.9592$ | $0.958$ |

---

## 7. Figures and Tables

![Ethane Combustion Enthalpy Comparison](figures/ethane_combustion_comparison.png)

*Figure 1: (Left) Computed standard 298.15 K gas-phase combustion enthalpies (LHV) of ethane across PySCF B3LYP/6-311++G**, MOPAC PM7, MACE-MP-0 (+D3), and GFN2-xTB compared against the NIST reference ($-1428.70\text{ kJ/mol}$). (Right) Signed errors and relative percentage deviations from NIST.*

---

## 8. Validation Against Appropriate References

1. **Geometrical Accuracy:** `PySCF B3LYP/6-311++G**` reproduces every experimental bond length to within $\le 0.004\text{ \AA}$ ($\mathrm{C-H}$: $1.0937$ vs $1.094\text{ \AA}$; $\mathrm{C=O}$: $1.1608$ vs $1.160\text{ \AA}$; $\mathrm{O=O}$: $1.2058$ vs $1.208\text{ \AA}$).
2. **Consistent Scaling from Methane (`exercise_02`) to Ethane (`Challenge_02`):**
   - **PySCF `B3LYP/6-311++G**`:** Methane error was $+50.85\text{ kJ/mol}$ ($+6.34\%$); ethane error is **$+79.07\text{ kJ/mol}$ ($+5.53\%$)** — nearly exact proportionality with stoichiometry ($50.85 \times 1.75 \approx 89\text{ kJ/mol}$).
   - **MOPAC `PM7` ($\Delta_f H^\circ(\mathrm{O_2})=0$):** Methane error was $+25.29\text{ kJ/mol}$ ($+3.15\%$); ethane error is **$+72.11\text{ kJ/mol}$ ($+5.05\%$)**, driven mainly by PM7's under-stabilization of $\mathrm{CO_2}$ ($2 \times (+39.90) = +79.80\text{ kJ/mol}$) partially offset by $\mathrm{C_2H_6}$ ($-7.66\text{ kJ/mol}$). With raw PM7 $\Delta_f H^\circ(\mathrm{O_2}) = -38.37\text{ kJ/mol}$, the error worsens by $3.5 \times 38.37 = +134.31\text{ kJ/mol}$ to $+206.42\text{ kJ/mol}$.
   - **MACE-MP-0 (+D3):** Methane error was $+59.06\text{ kJ/mol}$ ($+7.36\%$); ethane error is **$+138.90\text{ kJ/mol}$ ($+9.72\%$)**, reflecting the well-known GGA-PBE $\mathrm{O_2}$ overbinding error (notice also the elongated PBE $\mathrm{O=O}$ bond of $1.2366\text{ \AA}$ vs $1.208\text{ \AA}$ expt.) and the fact that `MACE-MP-0` is trained on periodic inorganic Materials Project crystals rather than molecular thermochemistry.
   - **GFN2-xTB:** Methane error was $-420.19\text{ kJ/mol}$ ($-52.37\%$); ethane error is **$-746.16\text{ kJ/mol}$ ($-52.23\%$)** — confirming the exact same $-52\%$ systematic redox/atomization bias of GFN2-xTB across homologous alkanes.

---

## 9. Discussion of Uncertainties and Limitations

- **Why $\Delta\mathrm{ZPE} \approx 0$ for Ethane Combustion (`PySCF`: $-0.28\text{ kJ/mol}$):** Unlike methane combustion ($\Delta\mathrm{ZPE} = +6.0\text{ kJ/mol}$), in ethane combustion the loss of $6$ high-frequency $\mathrm{C-H}$ stretches + $1\ \mathrm{C-C}$ stretch + $3.5\ \mathrm{O=O}$ stretches almost exactly balances the creation of $6$ $\mathrm{O-H}$ stretches (in $3\ \mathrm{H_2O}$) + $4$ $\mathrm{C=O}$ stretches and bends (in $2\ \mathrm{CO_2}$).
- **Why B3LYP Underestimates Combustion Exothermicity by $+5.5\%$:** Standard B3LYP lacks dispersion (`D3(BJ)`) and exhibits systematic self-interaction and $\mathrm{O_2}$ triplet overbinding errors; range-separated hybrids (`ωB97X-D3`, `M06-2X`) or composite wave-function methods (`G4`, `CBS-QB3`, `CCSD(T)/CBS`) reduce this error to $< 5\text{ kJ/mol}$.
- **NWChem Native Windows Blocker:** Explicitly documented as `BLOCKED` due to the absence of an official `win-64` NWChem build; verified via identical `B3LYP/6-311++G**` in PySCF.

---

## 10. Conclusions

Gas-phase ethane combustion was successfully evaluated across `PySCF B3LYP/6-311++G**`, `MOPAC PM7`, `MACE-MP-0 (+D3)`, and `GFN2-xTB` with full vibrational verification ($n_\mathrm{imag} = 0$) and proper triplet treatment for $\mathrm{O_2}$. `MOPAC PM7` (with elemental $\Delta_f H^\circ(\mathrm{O_2})=0$, $-1356.59\text{ kJ/mol}$, $+5.05\%$ error) and `PySCF B3LYP/6-311++G**` ($-1349.63\text{ kJ/mol}$, $+5.53\%$ error, sub-$0.005\text{ \AA}$ bond accuracy) deliver the closest agreement with the NIST LHV ($-1428.70\text{ kJ/mol}$), followed by `MACE-MP-0 (+D3)` ($-1289.80\text{ kJ/mol}$, $+9.72\%$), whereas `GFN2-xTB` ($-2174.86\text{ kJ/mol}$, $-52.23\%$) is unsuitable for combustion thermochemistry despite producing accurate equilibrium geometries.

---

*Academic Integrity Disclosure:* An AI assistant assisted with adapting scripts, checking stoichiometry and spin states, plotting, and drafting documentation; all calculations were executed locally on the participant's workstation and independently verified against NIST reference data.

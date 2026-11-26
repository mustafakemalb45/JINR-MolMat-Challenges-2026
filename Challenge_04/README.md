# Challenge 04 — Diels–Alder $[4+2]$ Cycloaddition Reaction Enthalpies

**Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)  
**School:** JINR BLTP One-Day Hybrid School on Molecular and Materials Modeling (20 November 2026)  
**Instructors:** Miroslav Iliaš & Dipayan Sen

---

## 1. Official Challenge Requirements

From `exercise_04/README.md` in the official course repository (`commit 7e295b8`), Challenge 04 comprises **two explicit tasks**:

1. **Challenge 04a — Substituted Diels–Alder Reaction (`MOPAC`, `xTB`, `MACE`):**
   $$\mathrm{C_4H_6(g,\;1,3\text{-}butadiene) + C_3H_3N(g,\;acrylonitrile) \longrightarrow C_7H_9N(g,\;4\text{-}cyanocyclohexene)}$$
   - NIST / Pedley gas-phase formation enthalpies ($\Delta_f H^\circ_{298.15\text{ K}}$):
     - 1,3-Butadiene: $+110.0 \pm 0.8\text{ kJ/mol}$
     - Acrylonitrile: $+180.6 \pm 1.7\text{ kJ/mol}$
     - 4-Cyanocyclohexene: $+120.5 \pm 1.5\text{ kJ/mol}$
   - Standard reaction enthalpy: **$\Delta_r H^\circ(298.15\text{ K}) = -170.1\text{ kJ/mol}$** ($-1.7630\text{ eV}$, $-40.65\text{ kcal/mol}$).

2. **Challenge 04b — Parent Example Diels–Alder Reaction with `PySCF`:**
   $$\mathrm{C_4H_6(g,\;1,3\text{-}butadiene) + C_2H_4(g,\;ethene) \longrightarrow C_6H_{10}(g,\;cyclohexene)}$$
   - NIST gas-phase reaction enthalpy: **$\Delta_r H^\circ(298.15\text{ K}) = -166.7\text{ kJ/mol}$** ($-1.7277\text{ eV}$, $-39.84\text{ kcal/mol}$).

---

## 2. Scientific Background

The Diels–Alder $[4+2]$ cycloaddition is a concerted pericyclic reaction converting two $\mathrm{C=C}$ $\pi$ bonds into two new $\mathrm{C-C}$ $\sigma$ bonds in a six-membered half-chair cyclohexene ring.
- **Substituent Effect (Acrylonitrile vs. Ethene):** Introducing the electron-withdrawing cyano group ($-\mathrm{C\equiv N}$) lowers the dienophile LUMO (accelerating kinetics dramatically) while shifting the thermodynamic exothermicity only modestly from $-166.7\text{ kJ/mol}$ (ethene) to $-170.1\text{ kJ/mol}$ (acrylonitrile, $\Delta\Delta_r H^\circ = -3.4\text{ kJ/mol}$) because conjugation between $\mathrm{C=C}$ and $\mathrm{C\equiv N}$ in acrylonitrile is lost upon cycloaddition.
- **Conformer Stereochemistry of 4-Cyanocyclohexene:** Substitution at C4 of half-chair cyclohexene creates **equatorial (`eq`)** and **axial (`ax`)** conformers. Because $-\mathrm{C\equiv N}$ is linear and sterically compact ($A$-value in cyclohexane $\approx 0.7\text{–}1.0\text{ kJ/mol}$), both conformers are populated at $298.15\text{ K}$ and must be evaluated explicitly.
- **Basis-Set & Dispersion Sensitivity in Associative Cycloadditions:** Because two isolated molecules condense into a single compact ring, double-zeta basis sets (`def2-SVP`) suffer substantial basis-set superposition and incompleteness errors (BSSE/BSIE $\sim 30\text{ kJ/mol}$), while standard non-dispersion hybrid functionals (`B3LYP`) underbind cycloadditions by $\sim 40\text{ kJ/mol}$ due to missing intramolecular dispersion in the cyclic adduct.

---

## 3. Computational Methodology

### 3.1 Challenge 04a (`MACE-OFF23`, `MOPAC PM7`, `GFN2-xTB`)
- **Molecular Construction:** `C4H6` ($s$-trans 1,3-butadiene, $C_{2h}$, $\sigma=2$) from `molecule("butadiene")`; `C3H3N` (acrylonitrile, $C_s$, $\sigma=1$) from `molecule("H2CCHCN")`; **both** `C7H9N_eq` and `C7H9N_ax` conformers of 4-cyanocyclohexene ($C_1$, $\sigma=1$, 17 atoms) built directly from the half-chair cyclohexene ring by replacing the equatorial or axial C4 hydrogen with a linear $-\mathrm{C\equiv N}$ group.
- **Convergence & Vibrations:** Tight ASE `BFGS` (`fmax = 0.0005 eV/Å`), followed by finite-difference harmonic Hessian (`ASE Vibrations`, $\delta = 0.01\text{ \AA}$) confirming $n_\mathrm{imag} = 0$ for every reactant and both product conformers across all three methods.
- **Thermochemistry:** `ASE IdealGasThermo` at $298.15\text{ K}$ for `MACE-OFF23` and `GFN2-xTB` (reporting both global-minimum `eq` and Boltzmann-weighted conformer enthalpy using $\Delta G^\circ_{298}(\mathrm{ax-eq})$); direct `FINAL HEAT OF FORMATION` at $298.15\text{ K}$ for `MOPAC PM7`.

### 3.2 Challenge 04b (`PySCF` All-Electron DFT)
- **Optimization & Harmonic Vibrations (`scripts/diels_alder_cyclohexene_pyscf.py`):** Adapted from `exercise_04/pyscf-ase/diels-alder-pyscf.py` using native Windows `PySCF 2.15.1` + `simple-dftd3 1.4.0` (`dftd3.pyscf`) with RI-JK density fitting (`density_fit=True`), `grid_level=4`, `conv_tol=1e-10`, analytic gradients (`grid_response=True`), `BFGS` (`fmax = 0.001 eV/Å`), and harmonic `ASE Vibrations` ($\delta = 0.01\text{ \AA}$) at `ωB97X-D3(BJ)/def2-SVP` (16 OpenMP threads).
- **Basis-Set & Functional Diagnostic Benchmark (`scripts/diels_alder_cyclohexene_pyscf_benchmark.py`):** To isolate basis-set error (`def2-SVP` $\to$ `def2-TZVP`) and verify dispersion double-counting on `ωB97X`, single-point `def2-TZVP` energies were evaluated on the verified stationary geometries across `ωB97M-V` (exact VV10 nonlocal correlation), `ωB97X-V`, `ωB97X-D + D3(BJ)`, `ωB97X` (bare & `+D3(BJ)`), `B3LYP` (bare & `-D3(BJ)`), and `PBE0-D3(BJ)`, combined with the verified harmonic ZPE + thermal enthalpy correction ($\Delta\mathrm{ZPE} + \Delta H_\mathrm{therm} = +28.25 - 8.42 = +19.84\text{ kJ/mol}$).

---

## 4. Software and Model Versions

| Task / Method | Software / Checkpoint | Precision / Device | Script |
| :--- | :--- | :--- | :--- |
| **04a: MACE-OFF23 (med.)** | `mace-torch 0.3.17`, `PyTorch 2.11.0+cu128` | `float64`, RTX 5090 CUDA | `scripts/diels_alder_acrylonitrile_mace.py` |
| **04a: MOPAC PM7** | `MOPAC 23.2.5`, `ASE 3.29.0` | Native `win-64` CPU | `scripts/diels_alder_acrylonitrile_mopac.py` |
| **04a: GFN2-xTB** | `xtb 6.7.1`, `xtb-python 22.1` | Native `win-64` CPU | `scripts/diels_alder_acrylonitrile_xtb.py` |
| **04b: PySCF Opt + Freq + TZVP** | `PySCF 2.15.1`, `simple-dftd3 1.4.0`, `libxc 7.1.2` | Native `win-64` CPU (16 OpenMP threads) | `scripts/diels_alder_cyclohexene_pyscf.py` & `*_benchmark.py` |

---

## 5. Execution Instructions

```powershell
# Challenge 04a — MACE-OFF23 (GPU, molmatmodel env)
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
D:\JINR-MolMat-2026\envs\molmatmodel\python.exe Challenge_04\scripts\diels_alder_acrylonitrile_mace.py

# Challenge 04a & 04b — MOPAC, xTB, and PySCF (CPU, qm_backends env)
$qm = "D:\JINR-MolMat-2026\envs\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
& "$qm\python.exe" Challenge_04\scripts\diels_alder_acrylonitrile_mopac.py
& "$qm\python.exe" Challenge_04\scripts\diels_alder_acrylonitrile_xtb.py
& "$qm\python.exe" Challenge_04\scripts\diels_alder_cyclohexene_pyscf.py
& "$qm\python.exe" Challenge_04\scripts\diels_alder_cyclohexene_pyscf_benchmark.py

# Generate comparative figure
D:\JINR-MolMat-2026\envs\molmatmodel\python.exe Challenge_04\scripts\plot_challenge04.py
```

---

## 6. Numerical Results

### 6.1 Challenge 04a: 1,3-Butadiene + Acrylonitrile $\longrightarrow$ 4-Cyanocyclohexene ($298.15\text{ K}$)

| Method | $\Delta E_\mathrm{elec}$ (kJ/mol) | $\Delta\mathrm{ZPE}$ (kJ/mol) | $\Delta H_\mathrm{therm}$ (kJ/mol) | $\Delta_r H^\circ_{298}$ (`eq`, kJ/mol) | Boltzmann $\Delta_r H^\circ_{298}$ | $\Delta H(\mathrm{ax-eq})$ (kJ/mol) | Error vs. NIST (`eq`) | Rel. Error (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **MACE-OFF23 (med.)** | $-193.32$ | $+24.76$ | $-6.80$ | **$-175.36$** | **$-174.87$** | $+1.53$ (`67.8% eq`) | **$-5.26$** (`-4.77` Boltz.) | **$-3.09\%$** |
| **MOPAC PM7** | — *(built-in)* | — *(built-in)* | — | **$-181.58$** | — | $+2.39$ | **$-11.48$** | **$-6.75\%$** |
| **GFN2-xTB** | $-275.39$ | $+24.19$ | $-5.22$ | **$-256.42$** | $-256.12$ | $+0.72$ (`59.6% eq`) | $-86.32$ | $-50.74\%$ |
| **NIST / Pedley Ref.** | — | — | — | **$-170.10$** | — | — | $0.00$ | $0.00\%$ |

All 12 stationary points (4 species $\times$ 3 methods) converged tightly ($f_\max \le 4.8\times 10^{-4}\text{ eV/\AA}$) with $n_\mathrm{imag} = 0$.

### 6.2 Challenge 04b: 1,3-Butadiene + Ethene $\longrightarrow$ Cyclohexene via `PySCF` ($298.15\text{ K}$)

**Optimized Geometries & Harmonic Vibrations (`ωB97X-D3(BJ)/def2-SVP`, all $n_\mathrm{imag} = 0$):**
- $\mathrm{C_4H_6}$: 18 BFGS steps, $f_\max = 9.41\times 10^{-4}\text{ eV/\AA}$, $\mathrm{ZPE} = 2.3346\text{ eV}$, $r(\mathrm{C=C}) = 1.3355\text{ \AA}$ (Expt $1.341\text{ \AA}$).
- $\mathrm{C_2H_4}$: 9 BFGS steps, $f_\max = 6.69\times 10^{-5}\text{ eV/\AA}$, $\mathrm{ZPE} = 1.3959\text{ eV}$, $r(\mathrm{C=C}) = 1.3293\text{ \AA}$ (Expt $1.339\text{ \AA}$).
- $\mathrm{C_6H_{10}}$: 64 BFGS steps, $f_\max = 6.87\times 10^{-4}\text{ eV/\AA}$, $\mathrm{ZPE} = 4.0233\text{ eV}$, $r(\mathrm{C=C}) = 1.3352\text{ \AA}$ (Expt $1.335\text{ \AA}$ — accurate to $0.0002\text{ \AA}$!), ring $\mathrm{C-C}$ = $1.5050, 1.5266, 1.5254\text{ \AA}$ (exact $C_2$ half-chair symmetry).
- Verified harmonic corrections: **$\Delta\mathrm{ZPE} = +28.25\text{ kJ/mol}$**, **$\Delta H_\mathrm{therm} = -8.42\text{ kJ/mol}$** (total $\Delta H_\mathrm{corr} = +19.84\text{ kJ/mol}$).

| PySCF Level of Theory (`// ωB97X-D3(BJ)/def2-SVP`) | $\Delta E_\mathrm{elec}$ (kJ/mol) | $\Delta_r H^\circ_{298}$ (kJ/mol) | Error vs. NIST ($-166.70$) | Rel. Error (%) | Diagnostic Note |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`ωB97M-V / def2-TZVP`** *(VV10 nonlocal)* | $-198.36$ | **$-178.52$** | **$-11.82$** | **$-7.09\%$** | Best PySCF functional; matches MACE-OFF23 ($-173.35$) |
| **`B3LYP-D3(BJ) / def2-TZVP`** | $-168.94$ | **$-149.10$** | **$+17.60$** | **$+10.56\%$** | D3(BJ) corrects $+22.9\text{ kJ/mol}$ of bare B3LYP error |
| `ωB97X (bare 2008) / def2-TZVP` | $-207.44$ | $-187.60$ | $-20.90$ | $-12.54\%$ | Bare 2008 functional already overbinds cycloaddition |
| `ωB97X-D (XC) + D3(BJ) / def2-TZVP` | $-211.09$ | $-191.26$ | $-24.56$ | $-14.73\%$ | Range-separated hybrid + empirical D3(BJ) |
| `ωB97X-V / def2-TZVP` *(VV10 nonlocal)* | $-215.68$ | $-195.85$ | $-29.15$ | $-17.48\%$ | Known $\omega$B97X-V overbinding of $[4+2]$ rings |
| `PBE0-D3(BJ) / def2-TZVP` | $-219.66$ | $-199.83$ | $-33.13$ | $-19.87\%$ | Global hybrid GGA + D3(BJ) |
| `ωB97X + D3(BJ) / def2-TZVP` | $-230.09$ | $-210.25$ | $-43.55$ | $-26.13\%$ | Double-counts medium-range dispersion on bare 2008 `ωB97X` |
| `B3LYP (bare) / def2-TZVP` | $-146.05$ | $-126.21$ | $+40.49$ | $+24.29\%$ | Severe underbinding without dispersion |
| `ωB97X + D3(BJ) / def2-SVP` *(opt/freq basis)* | $-260.57$ | $-240.74$ | $-74.04$ | $-44.41\%$ | Adds $-30.5\text{ kJ/mol}$ double-zeta BSSE/BSIE |
| **NIST Experimental Reference** | — | **$-166.70$** | $0.00$ | $0.00\%$ | — |

---

## 7. Figures and Tables

![Diels-Alder Reaction Enthalpy Comparisons](figures/diels_alder_comparison.png)

*Figure 1: (Left) Challenge 04a — 1,3-butadiene + acrylonitrile $\to$ 4-cyanocyclohexene across MACE-OFF23, MOPAC PM7, and GFN2-xTB vs. NIST/Pedley ($-170.1\text{ kJ/mol}$). (Right) Challenge 04b — 1,3-butadiene + ethene $\to$ cyclohexene comparing PySCF DFT levels (`ωB97M-V/def2-TZVP`, `B3LYP-D3(BJ)/def2-TZVP`, `ωB97X-D3/def2-TZVP`, `ωB97X-D3/def2-SVP`) with official course MACE-OFF23/MOPAC results and NIST ($-166.7\text{ kJ/mol}$).*

---

## 8. Validation Against Appropriate References

1. **Challenge 04a:** `MACE-OFF23 (medium)` achieves **$-175.36\text{ kJ/mol}$** (`eq`) and **$-174.87\text{ kJ/mol}$** (Boltzmann-weighted), landing within **$-4.77\text{ to }-5.26\text{ kJ/mol}$ ($-2.8\text{ to }-3.1\%$)** of the NIST/Pedley experimental benchmark ($-170.1 \pm 2.4\text{ kJ/mol}$ combined uncertainty). Furthermore, comparing Challenge 04a ($-175.36$) against the parent reaction ($-173.35$), `MACE-OFF23` predicts a cyano substituent shift of **$-2.01\text{ kJ/mol}$**, closely tracking the experimental shift of **$-3.40\text{ kJ/mol}$**! `MOPAC PM7` ($-181.58\text{ kJ/mol}$, $-6.75\%$) is a strong runner-up, while `GFN2-xTB` ($-256.42\text{ kJ/mol}$, $-50.74\%$) displays the same minimal-basis $\pi \to \sigma$ overbinding seen in the parent reaction ($-259.99\text{ kJ/mol}$, $-56.0\%$).
2. **Challenge 04b (`PySCF`):** Our systematic basis-set and functional diagnosis demonstrates why double-zeta `def2-SVP` (`-240.74 kJ/mol`) should NEVER be trusted for associative reaction energies without a triple-zeta (`def2-TZVP`) single-point refinement ($+30.48\text{ kJ/mol}$ BSSE/BSIE shift!), and why adding empirical D3(BJ) onto the non-dispersion-fit 2008 `ωB97X` functional double-counts medium-range dispersion ($-22.68\text{ kJ/mol}$). Moving to the proper range-separated hybrid meta-GGA **`ωB97M-V/def2-TZVP`** yields **$-178.52\text{ kJ/mol}$** (within **$-11.82\text{ kJ/mol}$ / $-7.09\%$** of NIST), bridging directly to `MACE-OFF23`'s $-173.35\text{ kJ/mol}$ (trained at `ωB97M-D3(BJ)/def2-TZVPPD`).

---

## 9. Discussion of Uncertainties and Limitations

- **Experimental Uncertainty:** Propagating NIST/Pedley standard errors on $\Delta_f H^\circ$ ($\pm 0.8$, $\pm 1.7$, $\pm 1.5\text{ kJ/mol}$) gives $\pm 2.4\text{ kJ/mol}$ experimental uncertainty on Challenge 04a.
- **Conformer Population & Ring Inversion:** 4-Cyanocyclohexene undergoes rapid ring inversion between `eq` and `ax` half-chairs ($\Delta G^\circ_{298} = +1.84\text{ kJ/mol}$ in MACE-OFF23 $\Rightarrow 67.8\%\text{ eq} / 32.2\%\text{ ax}$). Including the Boltzmann ensemble average shifts $\Delta_r H^\circ_{298}$ by $+0.49\text{ kJ/mol}$ closer to experiment.
- **PySCF `HYB_MGGA_XC_WB97M_V` Implicit VV10 Note:** In PySCF 2.15.1, LibXC's `wb97m_v` automatically enables VV10 nonlocal correlation (`do_nlc() = True`); adding `dftd3` on top of `HYB_MGGA_XC_WB97M_V` without disabling `nlc` double-counts dispersion ($-197.74$ vs $-178.52\text{ kJ/mol}$). Using `ωB97M-V` with its native VV10 avoids this pitfall completely.

---

## 10. Conclusions

Both parts of Challenge 04 were executed and validated rigorously:
- **Challenge 04a:** `MACE-OFF23` ($-175.36\text{ kJ/mol}$ `eq`, $-174.87\text{ kJ/mol}$ Boltzmann; $-3.1\%$ error) and `MOPAC PM7` ($-181.58\text{ kJ/mol}$; $-6.8\%$ error) accurately reproduce the NIST/Pedley reaction enthalpy ($-170.1\text{ kJ/mol}$) and equatorial conformer preference, whereas `GFN2-xTB` ($-256.42\text{ kJ/mol}$) exhibits severe minimal-basis $\pi \to \sigma$ overbinding.
- **Challenge 04b:** All-electron `PySCF` optimization and harmonic frequency analysis (`n_imag = 0`) followed by `def2-TZVP` functional benchmarking showed a $+30.5\text{ kJ/mol}$ `def2-SVP → def2-TZVP` basis-set correction and achieved **$-178.52\text{ kJ/mol}$** (`-7.09%`) at `ωB97M-V/def2-TZVP` and **$-149.10\text{ kJ/mol}$** (`+10.56%`) at `B3LYP-D3(BJ)/def2-TZVP` versus NIST ($-166.70\text{ kJ/mol}$).

---

*Academic Integrity Disclosure:* An AI assistant assisted with conformer geometry construction, PySCF functional diagnostics, visualization, and documentation; every optimization, frequency calculation, and single-point DFT evaluation was genuinely executed on the participant's workstation.

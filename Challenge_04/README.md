# Challenge 04 — Diels–Alder $[4+2]$ Cycloaddition Reaction Enthalpies

**Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)  
**School:** JINR BLTP One-Day Hybrid School on Molecular and Materials Modeling (20 November 2026)  
**Instructors:** Miroslav Iliaš & Dipayan Sen

---

## 1. Official Challenge Requirements

From `exercise_04/README.md` (`commit 7e295b8`), Challenge 04 has two explicit tasks:

1. **Challenge 04a (`MOPAC`, `xTB`, `MACE`):** Gas-phase Diels–Alder enthalpy for:
   $$\mathrm{C_4H_6(g,\;1,3\text{-}butadiene) + C_3H_3N(g,\;acrylonitrile) \longrightarrow C_7H_9N(g,\;4\text{-}cyanocyclohexene)}$$
   - **Instructor-provided reference (`exercise_04/README.md`):** 1,3-butadiene $+110.0 \pm 0.8$, acrylonitrile $+180.6 \pm 1.7$, 4-cyanocyclohexene $+120.5 \pm 1.5\text{ kJ/mol}$ $\implies \Delta_r H^\circ(298.15\text{ K}) = \mathbf{-170.1\text{ kJ/mol}}$ ($-1.763\text{ eV}$).
   - *Reference Audit Note:* Independent verification against the NIST Chemistry WebBook confirmed gas-phase $\Delta_f H^\circ$ entries for 1,3-butadiene (CAS 106-99-0, ATcT $+111.23 \pm 0.28\text{ kJ/mol}$) and acrylonitrile (CAS 107-13-1, legacy NIST/Pedley $+180.6 \pm 1.7\text{ kJ/mol}$; ATcT $+187.23 \pm 0.60\text{ kJ/mol}$), whereas **4-cyanocyclohexene (3-cyclohexene-1-carbonitrile, CAS 100-45-8) does not have an evaluated experimental gas-phase $\Delta_f H^\circ$ entry in the NIST WebBook**. Therefore, $-170.1\text{ kJ/mol}$ is treated explicitly as the instructor-provided benchmark value rather than a primary NIST experimental determination.

2. **Challenge 04b (`PySCF`):** Gas-phase Diels–Alder enthalpy for the parent example reaction:
   $$\mathrm{C_4H_6(g,\;1,3\text{-}butadiene) + C_2H_4(g,\;ethene) \longrightarrow C_6H_{10}(g,\;cyclohexene)}$$
   - NIST / course reference: $\Delta_r H^\circ(298.15\text{ K}) = \mathbf{-166.7\text{ kJ/mol}}$ (ATcT check: $-4.24 - (111.23 + 52.47) = -167.9\text{ kJ/mol}$).

---

## 2. Scientific Background

The $[4+2]$ Diels–Alder cycloaddition converts two $\mathrm{C=C}$ $\pi$ bonds into two $\mathrm{C-C}$ $\sigma$ bonds within a six-membered half-chair cyclohexene ring. Substituting ethene with acrylonitrile ($-\mathrm{C\equiv N}$) produces equatorial (`eq`) and axial (`ax`) half-chair conformers of 4-cyanocyclohexene, both of which are thermally populated at $298.15\text{ K}$ due to the small steric $A$-value of linear $-\mathrm{C\equiv N}$. For DFT modeling of associative ring-forming reactions, both **basis-set convergence** (incompleteness error BSIE + superposition error BSSE) and **proper functional–dispersion pairing** (avoiding VV10+D3 or bare-functional+D3 double-counting) are critical.

---

## 3. Computational Methodology & LibXC / Dispersion Verification

### 3.1 Challenge 04a (`MACE-OFF23`, `MOPAC PM7`, `GFN2-xTB`)
- **Conformer Scope (Local vs. Global Minima):** `C4H6` initialized as *s*-trans ($C_{2h}$, $\sigma=2$, lowest-energy conformer; *s*-cis/gauche lies $\sim 12\text{ kJ/mol}$ higher); `C3H3N` planar $C_s$ ($\sigma=1$); both equatorial (`C7H9N_eq`) and axial (`C7H9N_ax`) half-chair conformers of 4-cyanocyclohexene ($\sigma=1$) optimized independently (higher-energy boat/twist-boat conformers were not sampled).
- **Convergence & Eckart Projection:** ASE `BFGS` (`fmax = 5e-4 eV/Å`) followed by harmonic Hessian analysis. All 12 Challenge 04a species-method stationary points and all 3 Challenge 04b PySCF stationary points were revalidated via analytical Eckart translational/rotational mass-weighted Hessian projection (`../eckart_hessian_revalidation_all40.json`), confirming $n_\mathrm{imag} = 0$ internal vibrational modes across all 15 species.

### 3.2 Challenge 04b (`PySCF 2.15.1` + `simple-dftd3 1.4.0`)
- **Geometry Optimization & Harmonic Frequencies (`scripts/diels_alder_cyclohexene_pyscf.py`):** `wb97x` (`HYB_GGA_XC_WB97X`) + `dftd3.pyscf(version="d3bj")` with `def2-SVP` (RI-JK density fitting, `grid_level=4`, `conv_tol=1e-10`, analytic gradients with `grid_response=True`, `BFGS fmax = 1e-3 eV/Å`, `ASE Vibrations delta = 0.01 Å`), confirming $n_\mathrm{imag} = 0$ for $\mathrm{C_4H_6}$, $\mathrm{C_2H_4}$, and half-chair $\mathrm{C_6H_{10}}$ ($C_2$, $\sigma=2$).
- **Exact LibXC & Dispersion Audit (`scripts/diels_alder_cyclohexene_pyscf_audit.py`):**
  - LibXC parameters verified directly via `pyscf.dft.libxc`:
    - `b3lyp`: `rsh=(0.0, 0.2, 0.0)`, `nlc=()`
    - `pbe0`: `rsh=(0.0, 0.25, 0.0)`, `nlc=()`
    - `wb97x` (2008): `rsh=(0.3, 1.0, -0.842294)`, `nlc=()`
    - `wb97x_v`: `rsh=(0.3, 1.0, -0.833)`, `nlc=(((6.0, 0.01), 1),)` (VV10 enabled by default!)
    - `wb97m_v`: `rsh=(0.3, 1.0, -0.85)`, `nlc=(((6.0, 0.01), 1),)` (VV10 enabled by default!)
  - **Strict Prevention of VV10 + D3(BJ) Double-Counting:** For `ωB97M-D3(BJ)` and `ωB97X-D3(BJ)` (Najibi & Goerigk 2018 parameterization based on the `wb97m_v` / `wb97x_v` XC kernels), VV10 was **explicitly disabled** (`mf.nlc = ""` and `mf.do_nlc = lambda *a, **kw: False`), verified quantitatively by comparing `wb97m_v` (VV10 ON: $\Delta E = -198.36\text{ kJ/mol}$) vs `wb97m_v` (VV10 OFF, no D3: $\Delta E = -173.25\text{ kJ/mol}$, proving VV10 contributes $-25.11\text{ kJ/mol}$) vs `wb97m_v` (VV10 OFF + `simple-dftd3` `RationalDampingParam(method="wb97m")`: $\Delta E = -173.25 - 19.21 = -192.47\text{ kJ/mol}$).
  - **Basis-Set Ladder & Diagnostic Fragment Ghost-Basis Test:** Evaluated `def2-SVP → def2-TZVP → def2-QZVP` single-point reaction energies. To obtain a qualitative, model-dependent diagnostic estimate of ghost-basis borrowing (BSSE) at the adduct geometry, Boys–Bernardi ghost-basis single points were evaluated on covalently partitioned $\mathrm{C_4H_6}$ and $\mathrm{C_2H_4}$ UKS triplet moieties at `def2-SVP` and `def2-TZVP`. Because cutting covalent $\sigma$ bonds into triplet fragments is not a unique partition of a bond-forming reaction, these values are treated strictly as a diagnostic estimate rather than a rigorous exact BSSE/BSIE decomposition.

---

## 4. Software and Model Versions

| Task / Method | Software / Checkpoint | Platform / Precision | Script |
| :--- | :--- | :--- | :--- |
| **04a: MACE-OFF23 (med.)** | `mace-torch 0.3.17`, `PyTorch 2.11.0+cu128` | RTX 5090 CUDA (`float64`) | `scripts/diels_alder_acrylonitrile_mace.py` |
| **04a: MOPAC PM7** | `MOPAC 23.2.5`, `ASE 3.29.0` | Native `win-64` CPU | `scripts/diels_alder_acrylonitrile_mopac.py` |
| **04a: GFN2-xTB** | `xtb 6.7.1`, `xtb-python 22.1` | Native `win-64` CPU | `scripts/diels_alder_acrylonitrile_xtb.py` |
| **04b: PySCF Opt/Freq + Audit** | `PySCF 2.15.1`, `simple-dftd3 1.4.0`, `libxc 7.1.2` | Native `win-64` CPU (16 threads) | `scripts/diels_alder_cyclohexene_pyscf.py` & `*_audit.py` |

---

## 5. Execution Instructions

```powershell
$EnvRoot = "<PATH_TO_CONDA_ENVS>"
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
& "$EnvRoot\molmatmodel\python.exe" Challenge_04\scripts\diels_alder_acrylonitrile_mace.py

$qm = "$EnvRoot\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
& "$qm\python.exe" Challenge_04\scripts\diels_alder_acrylonitrile_mopac.py
& "$qm\python.exe" Challenge_04\scripts\diels_alder_acrylonitrile_xtb.py
& "$qm\python.exe" Challenge_04\scripts\diels_alder_cyclohexene_pyscf.py
& "$qm\python.exe" Challenge_04\scripts\diels_alder_cyclohexene_pyscf_audit.py

& "$EnvRoot\molmatmodel\python.exe" Challenge_04\scripts\plot_challenge04.py
```

---

## 6. Numerical Results

### 6.1 Challenge 04a: 1,3-Butadiene + Acrylonitrile $\longrightarrow$ 4-Cyanocyclohexene ($298.15\text{ K}$)

| Method | $\Delta E_\mathrm{elec}$ (kJ/mol) | $\Delta\mathrm{ZPE}$ (kJ/mol) | $\Delta H_\mathrm{therm}$ (kJ/mol) | $\Delta_r H^\circ_{298}$ (`eq`, kJ/mol) | Boltzmann $\Delta_r H^\circ_{298}$ | $\Delta H(\mathrm{ax-eq})$ (kJ/mol) | Error vs. Course Ref. (`-170.1`) | Rel. Error (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **MACE-OFF23 (med.)** | $-193.32$ | $+24.76$ | $-6.80$ | **$-175.36$** | **$-174.87$** | $+1.53$ (`67.8% eq`) | $-5.26$ (`-4.77` Boltz.) | $-3.09\%$ |
| **MOPAC PM7** | — *(built-in)* | — *(built-in)* | — | **$-181.58$** | — | $+2.39$ | $-11.48$ | $-6.75\%$ |
| **GFN2-xTB** *(orig. `xtb-python 22.1`)* | $-275.39$ | $+24.19$ | $-5.22$ | **$-256.42$** | $-256.12$ | $+0.72$ (`59.6% eq`) | $-86.32$ | $-50.74\%$ |
| **GFN2-xTB** *(corr. `xtb 6.7.1 CLI` Eckart)* | $-275.39$ | $+26.08$ | $-7.10$ | **$-256.40$** | $-256.11$ | $+0.73$ (`59.7% eq`) | $-86.30$ | $-50.74\%$ |
| **Course Ref. (`Ex. 04`)** | — | — | — | **$-170.10$** | — | — | $0.00$ | $0.00\%$ |

### 6.2 Challenge 04b: 1,3-Butadiene + Ethene $\longrightarrow$ Cyclohexene via `PySCF` ($298.15\text{ K}$)

Harmonic vibrational analysis at `ωB97X+D3(BJ)/def2-SVP` (all $n_\mathrm{imag}=0$): $\mathrm{C_4H_6}$ $\mathrm{ZPE}=2.3346\text{ eV}$, $\mathrm{C_2H_4}$ $\mathrm{ZPE}=1.3959\text{ eV}$, $\mathrm{C_6H_{10}}$ $\mathrm{ZPE}=4.0233\text{ eV}$ ($r(\mathrm{C=C}) = 1.3352\text{ \AA}$ vs $1.335\text{ \AA}$ expt.); giving **$\Delta\mathrm{ZPE} = +28.25\text{ kJ/mol}$**, **$\Delta H_\mathrm{therm} = -8.42\text{ kJ/mol}$** ($\Delta H_\mathrm{corr} = +19.84\text{ kJ/mol}$).

| PySCF Functional & Basis (`// ωB97X+D3(BJ)/def2-SVP`) | VV10 Active? | $\Delta E_\mathrm{D3}$ (kJ/mol) | $\Delta E_\mathrm{elec}$ (kJ/mol) | $\Delta_r H^\circ_{298}$ (kJ/mol) | Error vs. NIST (`-166.70`) | Rel. Error (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`ωB97M-D3(BJ) / def2-QZVP`** | **No (verified)** | $-19.21$ | $-190.71$ | **$-170.87$** | **$-4.17$** | **$-2.50\%$** |
| **`ωB97M-D3(BJ) / def2-TZVP`** | **No (verified)** | $-19.21$ | $-192.47$ | **$-172.63$** | **$-5.93$** | **$-3.56\%$** |
| `ωB97M-V / def2-TZVP` | Yes ($-25.11$) | $0.00$ | $-198.36$ | $-178.52$ | $-11.82$ | $-7.09\%$ |
| `ωB97M (no disp) / def2-TZVP` | No | $0.00$ | $-173.25$ | $-153.42$ | $+13.28$ | $+7.97\%$ |
| `B3LYP-D3(BJ) / def2-TZVP` | No | $-22.89$ | $-168.94$ | $-149.10$ | $+17.60$ | $+10.56\%$ |
| `B3LYP (bare) / def2-TZVP` | No | $0.00$ | $-146.05$ | $-126.21$ | $+40.49$ | $+24.29\%$ |
| `ωB97X (2008 bare) / def2-TZVP` | No | $0.00$ | $-207.44$ | $-187.60$ | $-20.90$ | $-12.54\%$ |
| `ωB97X-D3(BJ) (XC=wb97x_v) / def2-TZVP` | No (verified) | $-22.68$ | $-213.41$ | $-193.58$ | $-26.88$ | $-16.12\%$ |
| `ωB97X-V / def2-TZVP` | Yes | $0.00$ | $-215.68$ | $-195.85$ | $-29.15$ | $-17.48\%$ |
| `PBE0-D3(BJ) / def2-TZVP` | No | $-12.15$ | $-219.66$ | $-199.83$ | $-33.13$ | $-19.87\%$ |
| `ωB97X (2008) + D3(BJ) / def2-TZVP` | No | $-22.68$ | $-230.11$ | $-210.27$ | $-43.57$ | $-26.14\%$ |
| `ωB97M-D3(BJ) / def2-SVP` | No (verified) | $-19.21$ | $-223.91$ | $-204.07$ | $-37.37$ | $-22.42\%$ |
| `ωB97X (2008) + D3(BJ) / def2-SVP` *(opt/freq)* | No | $-22.68$ | $-260.57$ | $-240.74$ | $-74.04$ | $-44.41\%$ |
| **NIST Experimental Reference** | — | — | — | **$-166.70$** | $0.00$ | $0.00\%$ |

### 6.3 Basis-Set Ladder (`def2-SVP → TZVP → QZVP`) & Diagnostic Ghost-Basis Test

| Basis Transition / Diagnostic Term | `ωB97M-D3(BJ)` (kJ/mol) | `ωB97X (2008) + D3(BJ)` (kJ/mol) | Interpretation |
| :--- | :---: | :---: | :--- |
| Total `def2-SVP → def2-TZVP` shift | $+31.44$ | $+30.46$ | Combined basis-set convergence shift |
| Residual `def2-TZVP → def2-QZVP` shift | $+1.76$ | $+1.68$ | Indicates near-CBS convergence at `def2-TZVP` |
| Diagnostic adduct-fragment ghost test at `def2-SVP` | — | $-12.27$ (`C4H6`: $-5.52$, `C2H4`: $-6.74$) | Model-dependent UKS triplet-fragment ghost-basis shift |
| Diagnostic adduct-fragment ghost test at `def2-TZVP` | — | $-3.04$ (`C4H6`: $-1.41$, `C2H4`: $-1.63$) | Diagnostic ghost-basis change of $+9.22\text{ kJ/mol}$ (suggests intrinsic basis-set incompleteness also plays a major role, without constituting an exact unique BSSE/BSIE partition) |

---

## 7. Figures and Tables

![Diels-Alder Reaction Enthalpy Comparisons](figures/diels_alder_comparison.png)

*Figure 1: (Left) Challenge 04a reaction enthalpy across MACE-OFF23, MOPAC PM7, and GFN2-xTB vs. course reference ($-170.1\text{ kJ/mol}$). (Right) Challenge 04b PySCF clean functional/basis comparison (`VV10=OFF` verified for all D3(BJ) methods) vs. NIST ($-166.7\text{ kJ/mol}$).*

---

## 8. Validation Against Appropriate References

- **Challenge 04a:** `MACE-OFF23` ($-175.36\text{ kJ/mol}$ `eq`, $-174.87\text{ kJ/mol}$ Boltzmann) and `MOPAC PM7` ($-181.58\text{ kJ/mol}$) align well with the $-170.1\text{ kJ/mol}$ course reference; `GFN2-xTB` ($-256.42\text{ kJ/mol}$, $-50.7\%$) exhibits the same minimal-basis $\pi \to \sigma$ overbinding observed for the parent reaction.
- **Challenge 04b (`PySCF`):** Clean `ωB97M-D3(BJ)/def2-TZVP` (`VV10=OFF`) gives **$-172.63\text{ kJ/mol}$** ($-5.93\text{ kJ/mol}$ vs. NIST), close to `MACE-OFF23` ($-173.35\text{ kJ/mol}$, trained at `ωB97M-D3(BJ)/def2-TZVPPD`). Extending to `def2-QZVP` yields **$-170.87\text{ kJ/mol}$** ($-4.17\text{ kJ/mol}$, $-2.50\%$). Conversely, pairing empirical D3(BJ) with the 2008 non-dispersion-fit `ωB97X` XC functional overbinds by $-43.57\text{ kJ/mol}$ at `def2-TZVP` ($-74.04\text{ kJ/mol}$ at `def2-SVP`). The large `def2-SVP → def2-TZVP` shift ($+30.5\text{ to }+31.4\text{ kJ/mol}$) reflects severe small-basis error, while the model-dependent UKS triplet-fragment ghost-basis test ($-12.27 \to -3.04\text{ kJ/mol}$, change $+9.22\text{ kJ/mol}$) suggests that both ghost-basis borrowing and intrinsic basis-set incompleteness contribute substantially rather than attributing the entire shift to BSSE.

---

## 9. Discussion of Uncertainties and Limitations

- **Single-Point Frequencies:** All `def2-TZVP` and `def2-QZVP` enthalpies reuse harmonic ZPE and thermal enthalpy corrections from `def2-SVP` (a standard composite protocol; basis-set impact on $\Delta\mathrm{ZPE}$ for closed-shell hydrocarbons is typically $< 1\text{–}2\text{ kJ/mol}$).
- **4-Cyanocyclohexene Experimental Reference:** As noted in Section 1, the $-170.1\text{ kJ/mol}$ benchmark comes from the instructor's README and could not be independently verified in the NIST Chemistry WebBook.
- **Conformer Scope:** Only half-chair `eq` and `ax` minima were evaluated for 4-cyanocyclohexene; boat conformers lie substantially higher in energy and contribute negligibly at $298.15\text{ K}$.

---

## 10. Conclusions

Both Challenge 04a and Challenge 04b were executed and verified (`PASS WITH LIMITATIONS` due to the course-provided 4-cyanocyclohexene reference and half-chair conformer scope). `MACE-OFF23` ($-175.36\text{ kJ/mol}$) and `MOPAC PM7` ($-181.58\text{ kJ/mol}$) agree reasonably with the Challenge 04a course reference, while the audited `PySCF` protocol on Challenge 04b yields $-172.63\text{ kJ/mol}$ (`def2-TZVP`) and $-170.87\text{ kJ/mol}$ (`def2-QZVP`) at clean `ωB97M-D3(BJ)` (`VV10=OFF`) and demonstrates via the `SVP → TZVP → QZVP` ladder and a diagnostic ghost-basis test that `def2-SVP` suffers substantial basis-set error.

*AI Assistance Disclosure:* An AI assistant assisted with conformer setup, LibXC/VV10/BSSE audit scripting, visualization, and documentation; all calculations were executed locally.

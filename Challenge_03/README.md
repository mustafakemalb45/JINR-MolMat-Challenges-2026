# Challenge 03 — Gas-Phase Hydrogenation Enthalpy of Propene

**Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)  
**School:** JINR BLTP One-Day Hybrid School on Molecular and Materials Modeling (20 November 2026)  
**Instructors:** Miroslav Iliaš & Dipayan Sen

---

## 1. Official Challenge Requirements

From `exercise_03/README.md` (`commit 7e295b8`):

> *"With the help of AI agents, adapt the scripts (MOPAC, xTB, MACE) for **propene**:*
> $$\mathrm{C_3H_6(g) + H_2(g) \longrightarrow C_3H_8(g)}$$
> *The standard gas-phase hydrogenation enthalpy of propene at $298.15\text{ K}$ is **$-125.1\text{ kJ/mol}$** ($-1.30\text{ eV}$, or commonly rounded to $-124$ to $-125\text{ kJ/mol}$)."*

Course / NIST reference check ($298.15\text{ K}$, gas phase):
- Course README (`exercise_03/README.md`): $\mathrm{C_3H_6}$ $+20.41$, $\mathrm{H_2}$ $0.00$, $\mathrm{C_3H_8}$ $-104.7 \pm 0.5\text{ kJ/mol}$ $\implies \Delta_r H^\circ = \mathbf{-125.11\text{ kJ/mol}}$ ($-1.2967\text{ eV}$).
- Independent Active Thermochemical Tables (ATcT) / NIST WebBook check (CAS 115-07-1 & 74-98-6): $\mathrm{C_3H_6} = +20.08 \pm 0.17\text{ kJ/mol}$, $\mathrm{C_3H_8} = -105.00 \pm 0.15\text{ kJ/mol}$ $\implies \Delta_r H^\circ = -125.08 \pm 0.23\text{ kJ/mol}$ (agreeing with the course reference to $0.03\text{ kJ/mol}$).

---

## 2. Scientific Background

Hydrogenation of propene converts one $\mathrm{C=C}$ $\pi$ bond and one $\mathrm{H-H}$ $\sigma$ bond into two $\mathrm{C-H}$ $\sigma$ bonds. Relative to ethene hydrogenation ($-136.3\text{ kJ/mol}$), propene hydrogenation is less exothermic by $\approx 11.2\text{ kJ/mol}$ because methyl substitution stabilizes the alkene via hyperconjugation and $sp^3\text{–}sp^2$ bond strengthening. Key computational challenges include the large positive $\Delta\mathrm{ZPE}$ ($\approx +33\text{ to }+46\text{ kJ/mol}$), the known diatomic $\mathrm{H_2}$ edge-case errors in `MOPAC PM7` and `MACE-OFF23`, and isomer disambiguation (`C3H6_Cs` propene vs `C3H6_D3h` cyclopropane).

---

## 3. Computational Methodology

All three required backends (`MACE-OFF23 medium`, `MOPAC PM7`, `GFN2-xTB`) were adapted from `exercise_03`:
- **Species & Conformer Verification:** $\mathrm{H_2}$ (linear, $D_{\infty h}$, $\sigma=2$), $\mathrm{C_3H_6}$ (`C3H6_Cs`, $C_s$ propene, $\sigma=1$), $\mathrm{C_3H_8}$ (`C3H8`, staggered $C_{2v}$ propane, $\sigma=2$). All closed-shell singlets; atom conservation verified ($3\text{ C}, 8\text{ H}$).
- **Optimization & Eckart-Projected Vibrations:** ASE `BFGS` (`fmax = 5e-4 eV/Å`) followed by harmonic Hessian analysis. All 9 species-method combinations were revalidated via analytical Eckart translational/rotational mass-weighted Hessian projection (`../eckart_hessian_revalidation_all40.json`, using `xtb 6.7.1 CLI --hess` for GFN2-xTB), confirming $n_\mathrm{imag} = 0$ internal vibrational modes.
- **Thermochemistry:** `ASE IdealGasThermo` at $298.15\text{ K}$ for `MACE-OFF23` and `GFN2-xTB`; direct `FINAL HEAT OF FORMATION` at $298.15\text{ K}$ for `MOPAC PM7` (reporting both raw PM7 $\Delta_f H^\circ(\mathrm{H_2})$ and elemental reference $\Delta_f H^\circ(\mathrm{H_2}) \equiv 0.00\text{ kJ/mol}$).

---

## 4. Software and Model Versions

| Method | Software / Checkpoint | Platform / Precision | Script |
| :--- | :--- | :--- | :--- |
| **MACE-OFF23 (medium)** | `mace-torch 0.3.17`, `PyTorch 2.11.0+cu128`, `ASE 3.29.0` | RTX 5090 CUDA (`float64`) | `scripts/propene_hydrogenation_mace.py` |
| **MOPAC PM7** | `MOPAC 23.2.5`, `ASE 3.29.0` | Native `win-64` CPU | `scripts/propene_hydrogenation_mopac.py` |
| **GFN2-xTB** | `xtb 6.7.1`, `xtb-python 22.1`, `ASE 3.29.0` | Native `win-64` CPU | `scripts/propene_hydrogenation_xtb.py` |

---

## 5. Execution Instructions

```powershell
$EnvRoot = "<PATH_TO_CONDA_ENVS>"
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
& "$EnvRoot\molmatmodel\python.exe" Challenge_03\scripts\propene_hydrogenation_mace.py

$qm = "$EnvRoot\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
& "$qm\python.exe" Challenge_03\scripts\propene_hydrogenation_mopac.py
& "$qm\python.exe" Challenge_03\scripts\propene_hydrogenation_xtb.py

& "$EnvRoot\molmatmodel\python.exe" Challenge_03\scripts\plot_challenge03.py
```

---

## 6. Numerical Results

| Method | $\Delta E_\mathrm{elec}$ (kJ/mol) | $\Delta\mathrm{ZPE}$ (kJ/mol) | $\Delta E_{0\mathrm{K}}$ (kJ/mol) | $\Delta H_\mathrm{therm}$ (kJ/mol) | $\Delta_r H^\circ_{298}$ (kJ/mol) | $\Delta_r H^\circ_{298}$ (eV) | Error vs. NIST (kJ/mol) | Rel. Error (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **MACE-OFF23 (medium)** | $-157.64$ | $+46.23$ | $-111.41$ | $-7.55$ | **$-118.96$** | $-1.2329$ | $+6.15$ | $+4.92\%$ |
| **MOPAC PM7 ($\Delta_f H^\circ(\mathrm{H_2})=0$)** | — *(built-in)* | — *(built-in)* | — | — | **$-114.13$** | $-1.1829$ | $+10.98$ | $+8.77\%$ |
| **MOPAC PM7 (raw $\mathrm{H_2}$)** | — | — | — | — | $+19.80$ | $+0.2052$ | $+144.91$ | *(NDDO $\mathrm{H_2}$ artifact)* |
| **GFN2-xTB** *(orig. `xtb-python 22.1`)* | $-199.21$ | $+43.56$ | $-155.65$ | $-8.79$ | **$-164.44$** | $-1.7043$ | $-39.33$ | $-31.44\%$ |
| **GFN2-xTB** *(corr. `xtb 6.7.1 CLI` Eckart)* | $-199.21$ | $+41.71$ | $-157.50$ | $-7.73$ | **$-165.23$** | $-1.7125$ | $-40.12$ | $-32.07\%$ |
| **NIST / Course Reference** | — | — | — | — | **$-125.11$** | $-1.2967$ | $0.00$ | $0.00\%$ |

| Bond Length ($\text{\AA}$) | MACE-OFF23 | MOPAC PM7 | GFN2-xTB | Experimental Ref. |
| :--- | :---: | :---: | :---: | :---: |
| $\mathrm{H-H}$ in $\mathrm{H_2}$ | $0.6973$ | $0.7595$ | $0.7767$ | $0.741$ |
| $\mathrm{C=C}$ in $\mathrm{C_3H_6}$ | $1.3239$ | $1.3329$ | $1.3193$ | $1.336$ |
| $\mathrm{C-C}$ in $\mathrm{C_3H_6}$ | $1.4968$ | $1.4899$ | $1.4919$ | $1.501$ |
| $\mathrm{C-C}$ in $\mathrm{C_3H_8}$ | $1.5238$ | $1.5294$ | $1.5237$ | $1.532$ |

---

## 7. Figures and Tables

![Propene Hydrogenation Enthalpy Comparison](figures/propene_hydrogenation_comparison.png)

*Figure 1: Standard $298.15\text{ K}$ propene hydrogenation enthalpy across MACE-OFF23, MOPAC PM7, and GFN2-xTB (left) and electronic/ZPE/thermal decomposition for MACE-OFF23 and GFN2-xTB (right).*

---

## 8. Validation Against Appropriate References

- `MACE-OFF23` yields $-118.96\text{ kJ/mol}$ ($+6.15\text{ kJ/mol}$ or $+4.92\%$ vs NIST $-125.11\text{ kJ/mol}$) and reproduces the methyl hyperconjugation shift relative to ethene ($-131.30 \to -118.96$, shift $+12.34\text{ kJ/mol}$) within $1.15\text{ kJ/mol}$ of experiment ($+11.19\text{ kJ/mol}$) due to cancellation of the $\mathrm{H_2}$ error.
- `MOPAC PM7` yields $-114.13\text{ kJ/mol}$ ($+8.77\%$) when enforcing $\Delta_f H^\circ(\mathrm{H_2})=0$; raw PM7 gives $+19.80\text{ kJ/mol}$ due to $\Delta_f H^\circ_\mathrm{PM7}(\mathrm{H_2}) = -133.93\text{ kJ/mol}$.
- `GFN2-xTB` overestimates exothermicity ($-164.44\text{ kJ/mol}$, $-31.44\%$) due to minimal-basis $\pi \to \sigma$ overbinding.

---

## 9. Discussion of Uncertainties and Limitations

- **$\mathrm{H_2}$ Edge-Case Limitations:** In `MACE-OFF23`, $r(\mathrm{H-H}) = 0.6973\text{ \AA}$ and $\nu = 2719\text{ cm}^{-1}$ (vs $0.741\text{ \AA}$ and $\sim 4401\text{ cm}^{-1}$ harmonic), lowering $\mathrm{ZPE}(\mathrm{H_2})$ to $0.1686\text{ eV}$ and inflating $\Delta\mathrm{ZPE}$ by $\sim +10\text{ kJ/mol}$.
- **Harmonic Rigid-Rotor Approximation:** Methyl torsions ($\sim 198\text{–}273\text{ cm}^{-1}$) are treated harmonically rather than as hindered rotors ($< 1\text{ kJ/mol}$ impact at $298.15\text{ K}$).

---

## 10. Conclusions

All three required methods (`MACE-OFF23`, `MOPAC PM7`, `GFN2-xTB`) converged with $n_\mathrm{imag}=0$ on all nine species-method combinations (**PASS**). `MACE-OFF23` ($-118.96\text{ kJ/mol}$, $+4.92\%$) and reference-corrected `MOPAC PM7` ($-114.13\text{ kJ/mol}$, $+8.77\%$) agree closely with NIST ($-125.11\text{ kJ/mol}$), while `GFN2-xTB` ($-164.44\text{ kJ/mol}$, $-31.44\%$) retains its characteristic minimal-basis $\pi \to \sigma$ overbinding.

*AI Assistance Disclosure:* An AI assistant assisted with script adaptation, visualization, and documentation; all calculations were executed locally.

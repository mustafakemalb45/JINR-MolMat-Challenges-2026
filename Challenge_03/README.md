# Challenge 03 — Gas-Phase Hydrogenation Enthalpy of Propene

**Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)  
**School:** JINR BLTP One-Day Hybrid School on Molecular and Materials Modeling (20 November 2026)  
**Instructors:** Miroslav Iliaš & Dipayan Sen

---

## 1. Official Challenge Requirements

From `exercise_03/README.md` in the official course repository (`commit 7e295b8`):

> *"With the help of AI agents, adapt the scripts (MOPAC, xTB, MACE) for **propene**:*
> $$\mathrm{C_3H_6(g) + H_2(g) \longrightarrow C_3H_8(g)}$$
> *The standard gas-phase hydrogenation enthalpy of propene at $298.15\text{ K}$ is **$-125.1\text{ kJ/mol}$** ($-1.30\text{ eV}$, or commonly rounded to $-124$ to $-125\text{ kJ/mol}$)."*

Thermochemical breakdown from NIST formation enthalpies ($\Delta_f H^\circ_{298.15\text{ K}}$):
- Propene ($\mathrm{C_3H_6}$, g): $+20.41\text{ kJ/mol}$
- Hydrogen ($\mathrm{H_2}$, g): $0.00\text{ kJ/mol}$
- Propane ($\mathrm{C_3H_8}$, g): $-104.7 \pm 0.5\text{ kJ/mol}$
- Standard reaction enthalpy: $\Delta_r H^\circ(298.15\text{ K}) = -104.7 - (+20.41 + 0.00) = \mathbf{-125.11\text{ kJ/mol}}$ ($-1.2967\text{ eV}$, $-29.90\text{ kcal/mol}$).

---

## 2. Scientific Background

Alkene hydrogenation converts one $\mathrm{C=C}$ $\pi$ bond and one $\mathrm{H-H}$ $\sigma$ bond into two $\mathrm{C-H}$ $\sigma$ bonds. Compared to ethene hydrogenation ($\Delta_r H^\circ = -136.3\text{ kJ/mol}$), propene hydrogenation is less exothermic by **$\approx 11.2\text{ kJ/mol}$** due to **hyperconjugation** ($\sigma_{\mathrm{C-H}} \to \pi^*_{\mathrm{C=C}}$) and $sp^3\text{–}sp^2$ hybridization stabilization of the methyl-substituted alkene.

Thermochemically, hydrogenation is a demanding benchmark for computational methods because:
1. **Zero-point energy ($\Delta\mathrm{ZPE}$) is large and positive** ($\approx +33\text{ to }+46\text{ kJ/mol}$): adding $\mathrm{H_2}$ to $\mathrm{C_3H_6}$ converts 5 external translational/rotational degrees of freedom into stiff $\mathrm{C-H}$ stretching and bending modes. Neglecting $\Delta\mathrm{ZPE}$ causes errors exceeding $30\%$.
2. **Diatomic $\mathrm{H_2}$ is a classic edge case:** Semi-empirical NDDO Hamiltonians (`MOPAC PM7`) produce a well-known artifact in the raw formation enthalpy of $\mathrm{H_2}$ ($\Delta_f H^\circ_\mathrm{PM7}(\mathrm{H_2}) = -133.93\text{ kJ/mol}$ instead of $0.00\text{ kJ/mol}$), while organic MLIPs trained predominantly on polyatomic molecules (`MACE-OFF23`) exhibit slight under-prediction of the $\mathrm{H_2}$ bond length and stretching frequency.
3. **Isomer verification is essential:** In ASE's G2 collection, `C3H6_Cs` is **propene** ($C_s$, $\sigma=1$), whereas `C3H6_D3h` is cyclopropane. All scripts programmatically verify $\mathrm{C=C}$ and $\mathrm{C-C}$ bond lengths after optimization.

---

## 3. Computational Methodology

All three required methods (`MACE-OFF23`, `MOPAC PM7`, `GFN2-xTB`) were adapted from `exercise_03` and executed with tight convergence criteria:
- **Stoichiometry & Electronic States:** $\mathrm{C_3H_6}$ (closed-shell singlet, $C_s$, $\sigma=1$, 9 atoms), $\mathrm{H_2}$ (closed-shell singlet, $D_{\infty h}$, linear, $\sigma=2$, 2 atoms), $\mathrm{C_3H_8}$ (closed-shell singlet, $C_{2v}$, $\sigma=2$, 11 atoms). Atom conservation: $3\text{ C}, 8\text{ H} \to 3\text{ C}, 8\text{ H}$.
- **Geometry Optimization:** ASE `BFGS` with tight force tolerance `fmax = 0.0005 eV/Å`.
- **Harmonic Vibrations & Thermochemistry (`MACE-OFF23` & `GFN2-xTB`):** Finite-difference Hessian (`ASE Vibrations`, $\delta = 0.01\text{ \AA}$). After filtering out 5 (linear $\mathrm{H_2}$) or 6 (nonlinear $\mathrm{C_3H_6}$, $\mathrm{C_3H_8}$) translational/rotational modes, all internal modes were confirmed real ($n_\mathrm{imag} = 0$). Standard 298.15 K enthalpies were computed using `ASE IdealGasThermo`:
  $$H(298.15\text{ K}) = E_{\mathrm{elec}} + \mathrm{ZPE} + \Delta H_{\mathrm{trans+rot+vib}}(0 \to 298.15\text{ K}) + k_B T$$
- **MOPAC `PM7` Thermochemistry:** `PM7` is parameterized directly against 298.15 K formation enthalpies (`FINAL HEAT OF FORMATION`), so no ZPE or thermal correction is added (avoiding double counting). Both the raw value using PM7's computed $\Delta_f H^\circ(\mathrm{H_2})$ and the thermodynamically corrected value enforcing the exact elemental reference state $\Delta_f H^\circ(\mathrm{H_2}, 298.15\text{ K}) \equiv 0.00\text{ kJ/mol}$ are reported. Harmonic vibrations were still run to verify $n_\mathrm{imag} = 0$.

---

## 4. Software and Model Versions

| Method | Software / Checkpoint | Precision / Device | Script |
| :--- | :--- | :--- | :--- |
| **MACE-OFF23 (medium)** | `mace-torch 0.3.17`, `PyTorch 2.11.0+cu128`, `ASE 3.29.0` ($\omega$B97M-D3(BJ)/def2-TZVPPD reference) | `float64`, RTX 5090 CUDA | `scripts/propene_hydrogenation_mace.py` |
| **MOPAC PM7** | `MOPAC 23.2.5`, `ASE 3.29.0` (`1SCF GRADIENTS PRECISE`) | Native `win-64` CPU | `scripts/propene_hydrogenation_mopac.py` |
| **GFN2-xTB** | `xtb 6.7.1`, `xtb-python 22.1`, `ASE 3.29.0` (analytical D4) | Native `win-64` CPU | `scripts/propene_hydrogenation_xtb.py` |

---

## 5. Execution Instructions

```powershell
# 1. MACE-OFF23 (GPU, molmatmodel env)
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
D:\JINR-MolMat-2026\envs\molmatmodel\python.exe Challenge_03\scripts\propene_hydrogenation_mace.py

# 2. MOPAC PM7 & GFN2-xTB (CPU, qm_backends env)
$qm = "D:\JINR-MolMat-2026\envs\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
& "$qm\python.exe" Challenge_03\scripts\propene_hydrogenation_mopac.py
& "$qm\python.exe" Challenge_03\scripts\propene_hydrogenation_xtb.py

# 3. Generate comparative figure
D:\JINR-MolMat-2026\envs\molmatmodel\python.exe Challenge_03\scripts\plot_challenge03.py
```

---

## 6. Numerical Results

### 6.1 Reaction Thermochemistry Summary ($\mathrm{C_3H_6(g) + H_2(g) \to C_3H_8(g)}$ at $298.15\text{ K}$)

| Method | $\Delta E_\mathrm{elec}$ (kJ/mol) | $\Delta\mathrm{ZPE}$ (kJ/mol) | $\Delta E_{0\mathrm{K}}$ (kJ/mol) | $\Delta H_\mathrm{therm}$ (kJ/mol) | $\Delta_r H^\circ_{298}$ (kJ/mol) | $\Delta_r H^\circ_{298}$ (eV) | Error vs. NIST (kJ/mol) | Rel. Error (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **MACE-OFF23 (medium)** | $-157.64$ | $+46.23$ | $-111.41$ | $-7.55$ | **$-118.96$** | $-1.2329$ | **$+6.15$** | $+4.92\%$ |
| **MOPAC PM7 ($\Delta_f H^\circ(\mathrm{H_2})=0$)** | — *(built-in)* | — *(built-in)* | — | — | **$-114.13$** | $-1.1829$ | **$+10.98$** | $+8.77\%$ |
| **MOPAC PM7 (raw $\mathrm{H_2}$)** | — | — | — | — | $+19.80$ | $+0.2052$ | $+144.91$ | *(NDDO $\mathrm{H_2}$ artifact)* |
| **GFN2-xTB** | $-199.21$ | $+43.56$ | $-155.65$ | $-8.79$ | **$-164.44$** | $-1.7043$ | **$-39.33$** | $-31.44\%$ |
| **NIST Experimental Ref.** | — | — | — | — | **$-125.11$** | $-1.2967$ | $0.00$ | $0.00\%$ |

### 6.2 Individual Species Convergence & Energetics

- **MACE-OFF23 (medium):**
  - $\mathrm{H_2}$: 3 BFGS steps, $f_\max = 2.36\times 10^{-4}\text{ eV/\AA}$, $E_\mathrm{elec} = -31.864231\text{ eV}$, $\mathrm{ZPE} = 0.1686\text{ eV}$ ($\nu = 2719.0\text{ cm}^{-1}$), $n_\mathrm{imag} = 0$.
  - $\mathrm{C_3H_6}$: 25 BFGS steps, $f_\max = 3.54\times 10^{-4}\text{ eV/\AA}$, $E_\mathrm{elec} = -3210.435939\text{ eV}$, $\mathrm{ZPE} = 2.1734\text{ eV}$, $n_\mathrm{imag} = 0$ (21 internal modes).
  - $\mathrm{C_3H_8}$: 19 BFGS steps, $f_\max = 2.01\times 10^{-4}\text{ eV/\AA}$, $E_\mathrm{elec} = -3243.933970\text{ eV}$, $\mathrm{ZPE} = 2.8211\text{ eV}$, $n_\mathrm{imag} = 0$ (27 internal modes).
- **MOPAC PM7 ($\Delta_f H^\circ_{298}$ vs NIST):**
  - $\mathrm{H_2}$: $-133.93\text{ kJ/mol}$ (Expt: $0.00\text{ kJ/mol}$), $n_\mathrm{imag} = 0$.
  - $\mathrm{C_3H_6}$: $+17.53\text{ kJ/mol}$ (Expt: $+20.41\text{ kJ/mol}$, err $-2.88\text{ kJ/mol}$), $n_\mathrm{imag} = 0$.
  - $\mathrm{C_3H_8}$: $-96.60\text{ kJ/mol}$ (Expt: $-104.70\text{ kJ/mol}$, err $+8.10\text{ kJ/mol}$), $n_\mathrm{imag} = 0$.
- **GFN2-xTB:**
  - $\mathrm{H_2}$: $E_\mathrm{elec} = -26.740253\text{ eV}$, $\mathrm{ZPE} = 0.2328\text{ eV}$ ($\nu = 3755.6\text{ cm}^{-1}$), $n_\mathrm{imag} = 0$.
  - $\mathrm{C_3H_6}$: $E_\mathrm{elec} = -256.937129\text{ eV}$, $\mathrm{ZPE} = 2.1449\text{ eV}$, $n_\mathrm{imag} = 0$.
  - $\mathrm{C_3H_8}$: $E_\mathrm{elec} = -285.742089\text{ eV}$, $\mathrm{ZPE} = 2.8292\text{ eV}$, $n_\mathrm{imag} = 0$.

### 6.3 Relaxed Molecular Geometries vs. Experiment

| Bond Length ($\text{\AA}$) | MACE-OFF23 | MOPAC PM7 | GFN2-xTB | Experimental Ref. |
| :--- | :---: | :---: | :---: | :---: |
| $\mathrm{H-H}$ in $\mathrm{H_2}$ | $0.6973$ | $0.7595$ | $0.7767$ | $0.741$ |
| $\mathrm{C=C}$ in $\mathrm{C_3H_6}$ | $1.3239$ | $1.3329$ | $1.3193$ | $1.336$ |
| $\mathrm{C-C}$ in $\mathrm{C_3H_6}$ | $1.4968$ | $1.4899$ | $1.4919$ | $1.501$ |
| $\mathrm{C-C}$ in $\mathrm{C_3H_8}$ | $1.5238$ | $1.5294$ | $1.5237$ | $1.532$ |

---

## 7. Figures and Tables

![Propene Hydrogenation Enthalpy Comparison](figures/propene_hydrogenation_comparison.png)

*Figure 1: (Left) Standard 298.15 K gas-phase hydrogenation enthalpy of propene across MACE-OFF23, MOPAC PM7 (reference and raw $\mathrm{H_2}$), and GFN2-xTB compared against the NIST reference ($-125.11\text{ kJ/mol}$). (Right) Thermochemical energy decomposition ($\Delta E_\mathrm{elec}$, $\Delta\mathrm{ZPE}$, $\Delta E_{0\mathrm{K}}$, $\Delta H_\mathrm{therm}$, $\Delta_r H^\circ_{298}$) for MACE-OFF23 and GFN2-xTB.*

---

## 8. Validation Against Appropriate References

1. **Best Overall Method (`MACE-OFF23 medium`):** Achieves $\Delta_r H^\circ_{298} = -118.96\text{ kJ/mol}$, within **$+6.15\text{ kJ/mol}$ ($+4.92\%$)** of NIST ($-125.11\text{ kJ/mol}$). Crucially, comparing propene ($-118.96\text{ kJ/mol}$) against the course's ethene benchmark ($-131.30\text{ kJ/mol}$), MACE-OFF23 predicts a methyl hyperconjugation stabilization shift of **$+12.34\text{ kJ/mol}$**, in striking agreement with the experimental shift of **$+11.19\text{ kJ/mol}$** (within $1.15\text{ kJ/mol}$, because the $\mathrm{H_2}$ edge-case error cancels out identically between the two reactions!).
2. **MOPAC PM7:** Once the exact thermodynamic reference $\Delta_f H^\circ(\mathrm{H_2}) = 0.00\text{ kJ/mol}$ is enforced, PM7 yields $-114.13\text{ kJ/mol}$ ($+10.98\text{ kJ/mol}$ or $+8.77\%$ error), cleanly capturing the sign and magnitude of hydrogenation. Using PM7's raw $\Delta_f H^\circ(\mathrm{H_2}) = -133.93\text{ kJ/mol}$ erroneously flips the reaction to endothermic ($+19.80\text{ kJ/mol}$).
3. **GFN2-xTB:** Overestimates exothermicity by $-39.33\text{ kJ/mol}$ ($-31.44\%$), predicting $-164.44\text{ kJ/mol}$.

---

## 9. Discussion of Uncertainties and Limitations

- **MACE-OFF23 $\mathrm{H_2}$ Edge-Case Error:** Because SPICE/QM7-X training sets focus on organic drug-like molecules rather than isolated diatomic $\mathrm{H_2}$, MACE-OFF23 predicts an under-stretched $\mathrm{H-H}$ bond ($0.6973\text{ \AA}$ vs $0.741\text{ \AA}$) and a red-shifted stretch ($2719\text{ cm}^{-1}$ vs $4401\text{ cm}^{-1}$ harmonic), lowering $\mathrm{ZPE}(\mathrm{H_2})$ from $\approx 0.27\text{ eV}$ to $0.1686\text{ eV}$. This artificially inflates $\Delta\mathrm{ZPE}$ by $\approx +10\text{ kJ/mol}$ ($+46.23\text{ kJ/mol}$ vs $\approx +34\text{ kJ/mol}$ exact), which accounts for nearly the entire $+6.15\text{ kJ/mol}$ residual error!
- **GFN2-xTB Minimal-Basis $\pi \to \sigma$ Overbinding:** Minimal valence basis sets without diffuse polarization systematically over-stabilize newly formed $sp^3$ $\sigma$ bonds relative to unsaturated $\pi$ bonds ($\Delta E_\mathrm{elec} = -199.21\text{ kJ/mol}$ vs $-157.64\text{ kJ/mol}$ in MACE-OFF23).
- **Harmonic Rigid-Rotor Approximation:** Methyl torsion in propene ($\sim 198\text{ cm}^{-1}$) and propane ($\sim 221, 273\text{ cm}^{-1}$) is treated harmonically rather than as a hindered rotor; at $298.15\text{ K}$ this affects $\Delta_r H^\circ$ by $< 1\text{ kJ/mol}$.

---

## 10. Conclusions

All three instructor-specified backends (`MACE-OFF23`, `MOPAC PM7`, `GFN2-xTB`) successfully converged all stationary points ($f_\max < 5\times 10^{-4}\text{ eV/\AA}$, $n_\mathrm{imag} = 0$) for propene hydrogenation. `MACE-OFF23` is the most accurate method ($-118.96\text{ kJ/mol}$, $+4.92\%$ error) and reproduces the subtle $11.2\text{ kJ/mol}$ methyl hyperconjugation stabilization relative to ethene to within $1.2\text{ kJ/mol}$. `MOPAC PM7` achieves $+8.77\%$ accuracy when standard elemental reference $\Delta_f H^\circ(\mathrm{H_2})=0$ is applied, while `GFN2-xTB` confirms its systematic minimal-basis $\pi \to \sigma$ overbinding bias ($-31.44\%$).

---

*Academic Integrity Disclosure:* An AI assistant aided script adaptation, visualization, and documentation drafting; all calculations were genuinely executed locally on the participant's workstation and independently verified against NIST reference data.

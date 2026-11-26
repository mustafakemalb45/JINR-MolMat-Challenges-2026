# Challenge 05 — Coronene Dimer ($\mathrm{C_{48}H_{24}}$) and Dispersion Corrections

**Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)  
**School:** JINR BLTP One-Day Hybrid School on Molecular and Materials Modeling (20 November 2026)  
**Instructors:** Miroslav Iliaš & Dipayan Sen  
**Audit Classification:** `PASS WITH LIMITATIONS` *(All six methods $\times$ 47 fine $z$-points converged and verified; constrained 1D rigid-monomer slip-stacked PES scan rather than an unconstrained 216-DOF global optimization.)*

---

## 1. Official Challenge Requirements

From `exercise_05/README.md` (`commit 7e295b8`):

> *"Repeat the potential energy surface calculations on the coronene dimer while adding finer sampling along the intermolecular distance ($z$-points). With the help of AI agents, evaluate and explain how accurately dispersion interactions are treated across xTB, MOPAC, and MACE methods."*

---

## 2. Scientific Background

The parallel-displaced (slip-stacked, $\Delta x = 1.42\text{ \AA}$) coronene dimer ($\mathrm{C_{24}H_{12} \cdots C_{24}H_{12}}$, 72 atoms; system `C2C2PD` in the L7 benchmark) is a dispersion-dominated $\pi$-stacking complex. Each planar $D_{6h}$ coronene monomer has zero permanent dipole moment, so net attraction is dominated by London dispersion balanced at short range by Pauli repulsion.

**Verified Literature Benchmarks:**
- **L7 CCSD(T)/CBS benchmark:** Sedlák et al., *J. Chem. Theory Comput.* **9**, 3364–3374 (2013), DOI: [10.1021/ct400036b](https://doi.org/10.1021/ct400036b).
- **FN-DMC vs. CCSD(T) benchmark for large polarizable complexes:** Al-Hamdani et al., *Nat. Commun.* **12**, 3927 (2021), DOI: [10.1038/s41467-021-24119-3](https://doi.org/10.1038/s41467-021-24119-3).
- Course reference range for the slip-stacked coronene dimer: **$E_\mathrm{int} \approx -81.6\text{ to }-85.8\text{ kJ/mol}$** (course summary value $-82.0\text{ kJ/mol}$) at **$z_\mathrm{eq} \approx 3.38\text{ \AA}$**.

---

## 3. Computational Methodology

All six method variants (`MACE-OFF23 medium`, `MACE-MP-0 bare`, `MACE-MP-0 + D3`, `MOPAC PM7`, `MOPAC PM6-D3H4`, `GFN2-xTB`) were evaluated on an identical **47-point fine $z$-grid** from $2.80\text{ \AA}$ to $10.00\text{ \AA}$ ($\Delta z = 0.025\text{ \AA}$ across $3.20\text{–}3.60\text{ \AA}$). For each method, an isolated planar coronene monomer was relaxed with `BFGS` (`fmax = 0.005 eV/Å`), duplicated, translated by $(\Delta x = 1.42\text{ \AA}, 0, z)$, and evaluated as $E_\mathrm{int}(z) = E_\mathrm{dimer}(z) - 2 E_\mathrm{monomer}$. Natural cubic splines (`scipy.interpolate.CubicSpline`) extracted the continuous minimum $(z_\mathrm{eq}, E_\mathrm{min})$ and curvature $k_z$.

*Constrained PES Scope (Local vs. Global Minimum):* Because monomer internal coordinates, parallel orientation, and lateral slip ($\Delta x = 1.42\text{ \AA}$, $\Delta y = 0$) are held fixed, the reported minima are **1D constrained rigid-scan minima**, not unconstrained 216-DOF global minima of the coronene dimer.

---

## 4. Software and Model Versions

| Method | Dispersion Treatment | Software / Model | Script |
| :--- | :--- | :--- | :--- |
| **MACE-OFF23 (medium)** | Trained on $\omega$B97M-D3(BJ)/def2-TZVPPD within $r_\mathrm{cut}=5.0\text{ \AA}$ | `mace-torch 0.3.17`, RTX 5090 CUDA (`float64`) | `scripts/coronene_dimer_mace.py` |
| **MACE-MP-0 (bare)** | No explicit D3 (`dispersion=False`, $r_\mathrm{cut}=6.0\text{ \AA}$) | `mace-torch 0.3.17`, RTX 5090 CUDA (`float64`) | `scripts/coronene_dimer_mace.py` |
| **MACE-MP-0 (+D3)** | Additive DFT-D3 via `torch-dftd 0.5.3` | `mace-torch 0.3.17` + `torch-dftd 0.5.3` | `scripts/coronene_dimer_mace.py` |
| **MOPAC PM7** | Built-in empirical damped dispersion | `MOPAC 23.2.5`, `ASE 3.29.0` | `scripts/coronene_dimer_mopac.py` |
| **MOPAC PM6-D3H4** | Analytical Grimme D3 + H4 correction | `MOPAC 23.2.5`, `ASE 3.29.0` | `scripts/coronene_dimer_mopac.py` |
| **GFN2-xTB** | Charge-dependent analytical Grimme D4 | `xtb 6.7.1`, `xtb-python 22.1` | `scripts/coronene_dimer_xtb.py` |

---

## 5. Execution Instructions

```powershell
$EnvRoot = "<PATH_TO_PORTABLE_ENVS>"
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
& "$EnvRoot\molmatmodel\python.exe" Challenge_05\scripts\coronene_dimer_mace.py

$qm = "$EnvRoot\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
& "$qm\python.exe" Challenge_05\scripts\coronene_dimer_mopac.py
& "$qm\python.exe" Challenge_05\scripts\coronene_dimer_xtb.py

& "$EnvRoot\molmatmodel\python.exe" Challenge_05\scripts\plot_challenge05.py
```

---

## 6. Numerical Results

| Method | Grid $z_\mathrm{eq}$ ($\text{\AA}$) | Spline $z_\mathrm{eq}$ ($\text{\AA}$) | Spline $E_\mathrm{int}$ (kJ/mol) | Deviation vs. $-82.0$ kJ/mol | Curvature $k_z$ (kJ/(mol·$\text{\AA}^2$)) | $E(5.0\text{ \AA})$ | $E(6.0\text{ \AA})$ | $E(8.0\text{ \AA})$ | $E(10.0\text{ \AA})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **MOPAC PM6-D3H4** | $3.450$ | $3.4441$ | **$-70.56$** | $+11.44$ ($+14.0\%$) | $245.4$ | $-15.05$ | $-4.92$ | $-0.34$ | $+0.22$ |
| **GFN2-xTB (D4)** | $3.200$ | $3.1792$ | **$-98.19$** | $-16.19$ ($-19.7\%$) | $352.6$ | $-9.64$ | $+4.23$ | $+6.26$ | $+3.23$ |
| **MACE-OFF23 (med.)** | $3.550$ | $3.5569$ | **$-56.30$** | $+25.70$ ($+31.3\%$) | $311.3$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ |
| **MACE-MP-0 (bare)** | $3.700$ | $3.6885$ | **$-71.57$** | $+10.43$ ($+12.7\%$) | $209.9$ | $-15.89$ | $0.00$ | $0.00$ | $0.00$ |
| **MOPAC PM7** | $3.475$ | $3.4822$ | **$-118.38$** | $-36.38$ ($-44.4\%$) | $170.3$ | $-41.74$ | $-13.55$ | $-1.21$ | $+0.35$ |
| **MACE-MP-0 (+D3)** | $3.450$ | $3.4520$ | **$-162.63$** | $-80.63$ ($-98.3\%$) | $534.0$ | $-38.52$ | $-9.47$ | $-2.24$ | $-0.70$ |
| **Ref. CCSD(T)/FN-DMC** | — | $\approx 3.38$ | $-81.6\text{ to }-85.8$ | $0.00$ | — | — | — | — | $\to 0^-$ |

---

## 7. Figures and Tables

![Coronene Dimer PES Across All Six Methods](figures/coronene_dimer_pes_all_methods.png)

*Figure 1: Full 47-point intermolecular PES (left) and equilibrium-well detail with $\Delta z = 0.025\text{ \AA}$ sampling (right) compared against the CCSD(T)/CBS & FN-DMC benchmark range.*

![Coronene Dimer Long-Range Dispersion Tail](figures/coronene_dimer_dispersion_tail.png)

*Figure 2: Long-range tail ($4.2\text{–}10.0\text{ \AA}$) comparing finite radial cutoff truncation in local MLIPs against continuous analytical dispersion tails in semi-empirical methods.*

---

## 8. Validation Against Appropriate References

1. **`MOPAC PM6-D3H4`** shows the smallest balanced deviation in both equilibrium separation ($3.444\text{ \AA}$, $+0.06\text{ \AA}$) and interaction energy ($-70.56\text{ kJ/mol}$, $+14.0\%$) with smooth long-range decay.
2. **`GFN2-xTB`** modestly overbinds ($-98.19\text{ kJ/mol}$, $-19.7\%$) at a shortened interplanar distance ($3.179\text{ \AA}$, $-0.20\text{ \AA}$).
3. **`MACE-OFF23`** underbinds ($-56.30\text{ kJ/mol}$, $+31.3\%$): its $5.0\text{ \AA}$ radial message-passing cutoff causes $E_\mathrm{int}(z)$ to vanish identically for $z \ge 5.0\text{ \AA}$, omitting long-range inter-monomer pair contributions.
4. **`MACE-MP-0` (bare vs. +D3):** Without explicit D3 (`dispersion=False`), `MACE-MP-0` already produces a deep attractive well at $3.689\text{ \AA}$ ($-71.57\text{ kJ/mol}$; note that the original coarse grid missed $3.65\text{–}3.75\text{ \AA}$ and reported $3.60\text{ \AA}$), which vanishes for $z \ge 6.0\text{ \AA}$ due to its $6.0\text{ \AA}$ radial cutoff. Because bare semi-local PBE is typically weakly binding or repulsive for $\pi$-stacked polycyclic aromatics, this substantial bare-model attraction is likely an artifact of transferring an inorganic-crystal MLIP (trained on Materials Project PBE structures) to an isolated organic molecular dimer. Adding `torch-dftd` D3 on top deepens the well to $-162.63\text{ kJ/mol}$ (nearly twice the CCSD(T)/FN-DMC benchmark), consistent with excessive additive attraction (possible double-counting of effective medium-range attraction already absorbed into the bare MLIP), although a rigorous energy decomposition of the neural-network potential was not performed.
5. **`MOPAC PM7`** overbinds ($-118.38\text{ kJ/mol}$, $-44.4\%$), consistent with pairwise empirical dispersion fitted primarily to smaller complexes without many-body dispersion (MBD) screening.

---

## 9. Discussion of Uncertainties and Limitations

- **Long-Range Positive Interaction Feature ($6.0\text{–}10.0\text{ \AA}$):** Between $6.0$ and $10.0\text{ \AA}$, `GFN2-xTB` rises to a positive maximum of $+6.82\text{ kJ/mol}$ at $7.0\text{ \AA}$ before decaying to $+3.23\text{ kJ/mol}$ at $10.0\text{ \AA}$, and `PM6-D3H4` / `PM7` show small positive values ($+0.22\text{–}0.35\text{ kJ/mol}$) at $10.0\text{ \AA}$. While a positive long-range feature in parallel face-to-face aromatic stacks is qualitatively consistent with electrostatic repulsion (e.g., quadrupole–quadrupole interactions or multipole/charge-equilibration terms in GFN2-xTB) decaying more slowly than $-C_6/z^6$ dispersion, an explicit energy decomposition into electrostatic, exchange, and D4 terms was not performed; therefore this attribution remains a qualitative interpretation rather than a decomposed proof.
- **Constrained Rigid-Monomer Scan & Pairwise Dispersion:** Monomer relaxation upon complexation, lateral/rotational relaxation, and electrodynamic many-body dispersion (MBD) screening are not included.

---

## 10. Conclusions

The unified 47-point fine $z$-scan with cubic-spline analysis provides a direct comparison of dispersion behavior across semi-empirical and MLIP methods (**PASS WITH LIMITATIONS** due to the constrained 1D rigid-monomer geometry). `MOPAC PM6-D3H4` ($-70.56\text{ kJ/mol}$ at $3.444\text{ \AA}$) and `GFN2-xTB` ($-98.19\text{ kJ/mol}$ at $3.179\text{ \AA}$) bracket the CCSD(T)/FN-DMC benchmark ($-81.6\text{ to }-85.8\text{ kJ/mol}$ at $3.38\text{ \AA}$), while local MLIPs exhibit finite radial cutoff truncation (`MACE-OFF23` at $5.0\text{ \AA}$, bare `MACE-MP-0` at $6.0\text{ \AA}$) and severe overbinding when `torch-dftd` D3 is added to `MACE-MP-0`.

*AI Assistance Disclosure:* An AI assistant assisted with fine-grid unification, spline fitting, plotting, and documentation; all 282 dimer single-point evaluations and 6 monomer relaxations were executed locally.

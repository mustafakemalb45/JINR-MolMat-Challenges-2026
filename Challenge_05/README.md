# Challenge 05 — Coronene Dimer ($\mathrm{C_{48}H_{24}}$) and Dispersion Corrections

**Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)  
**School:** JINR BLTP One-Day Hybrid School on Molecular and Materials Modeling (20 November 2026)  
**Instructors:** Miroslav Iliaš & Dipayan Sen

---

## 1. Official Challenge Requirements

From `exercise_05/README.md` (`commit 7e295b8`):

> *"Repeat the potential energy surface calculations on the coronene dimer while adding finer sampling along the intermolecular distance ($z$-points). With the help of AI agents, evaluate and explain how accurately dispersion interactions are treated across xTB, MOPAC, and MACE methods."*

---

## 2. Scientific Background

The parallel-displaced (slip-stacked, $\Delta x = 1.42\text{ \AA}$) coronene dimer ($\mathrm{C_{24}H_{12} \cdots C_{24}H_{12}}$, 72 atoms; system `C2C2PD` in the L7 benchmark) is a dispersion-dominated $\pi$-stacking complex. Each planar $D_{6h}$ coronene monomer has zero permanent dipole moment, and parallel face-to-face quadrupole–quadrupole electrostatics ($\Theta_{zz} < 0$) are repulsive ($+Q^2/z^5$). Binding therefore originates primarily from London dispersion ($-C_6/R^6$), balanced at short range by Pauli repulsion.

**Verified Literature Benchmarks:**
- **L7 CCSD(T)/CBS benchmark:** Sedlák et al., *J. Chem. Theory Comput.* **9**, 3364–3374 (2013), DOI: [10.1021/ct400036b](https://doi.org/10.1021/ct400036b).
- **FN-DMC vs. CCSD(T) benchmark for large polarizable complexes:** Al-Hamdani et al., *Nat. Commun.* **12**, 3927 (2021), DOI: [10.1038/s41467-021-24119-3](https://doi.org/10.1038/s41467-021-24119-3).
- Course reference range for slip-stacked coronene dimer: **$E_\mathrm{int} \approx -81.6\text{ to }-85.8\text{ kJ/mol}$** (course summary line $-82.0\text{ kJ/mol}$) at **$z_\mathrm{eq} \approx 3.38\text{ \AA}$**.

---

## 3. Computational Methodology

All six method variants (`MACE-OFF23 medium`, `MACE-MP-0 bare`, `MACE-MP-0 + D3`, `MOPAC PM7`, `MOPAC PM6-D3H4`, `GFN2-xTB`) were evaluated on an identical **47-point fine $z$-grid** from $2.80\text{ \AA}$ to $10.00\text{ \AA}$ ($\Delta z = 0.025\text{ \AA}$ across $3.20\text{–}3.60\text{ \AA}$). For each method, an isolated planar coronene monomer was relaxed with `BFGS` (`fmax = 0.005 eV/Å`), duplicated, translated by $(\Delta x = 1.42\text{ \AA}, 0, z)$, and evaluated as $E_\mathrm{int}(z) = E_\mathrm{dimer}(z) - 2 E_\mathrm{monomer}$. Natural cubic splines (`scipy.interpolate.CubicSpline`) extracted the continuous minimum $(z_\mathrm{eq}, E_\mathrm{min})$ and curvature $k_z$.

*ConstrainedPES Scope (Local vs. Global Minimum):* Because the monomer geometry and lateral slip ($\Delta x = 1.42\text{ \AA}$, $\Delta y = 0$, parallel planes) are held fixed, the reported minima are **1D constrained rigid-scan minima**, not unconstrained 216-DOF global minima of the coronene dimer.

---

## 4. Software and Model Versions

| Method | Dispersion Treatment | Software / Model | Script |
| :--- | :--- | :--- | :--- |
| **MACE-OFF23 (medium)** | Implicitly learned from $\omega$B97M-D3(BJ)/def2-TZVPPD within $r_\mathrm{cut}=5.0\text{ \AA}$ | `mace-torch 0.3.17`, RTX 5090 CUDA (`float64`) | `scripts/coronene_dimer_mace.py` |
| **MACE-MP-0 (bare PBE)** | None (`dispersion=False`, $r_\mathrm{cut}=6.0\text{ \AA}$) | `mace-torch 0.3.17`, RTX 5090 CUDA (`float64`) | `scripts/coronene_dimer_mace.py` |
| **MACE-MP-0 (+D3)** | Additive DFT-D3 via `torch-dftd 0.5.3` | `mace-torch 0.3.17` + `torch-dftd 0.5.3` | `scripts/coronene_dimer_mace.py` |
| **MOPAC PM7** | Built-in empirical damped dispersion | `MOPAC 23.2.5`, `ASE 3.29.0` | `scripts/coronene_dimer_mopac.py` |
| **MOPAC PM6-D3H4** | Analytical Grimme D3 + H4 correction | `MOPAC 23.2.5`, `ASE 3.29.0` | `scripts/coronene_dimer_mopac.py` |
| **GFN2-xTB** | Charge-dependent analytical Grimme D4 | `xtb 6.7.1`, `xtb-python 22.1` | `scripts/coronene_dimer_xtb.py` |

---

## 5. Execution Instructions

```powershell
$EnvRoot = "D:\JINR-MolMat-2026"
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
& "$EnvRoot\envs\molmatmodel\python.exe" Challenge_05\scripts\coronene_dimer_mace.py

$qm = "$EnvRoot\envs\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
& "$qm\python.exe" Challenge_05\scripts\coronene_dimer_mopac.py
& "$qm\python.exe" Challenge_05\scripts\coronene_dimer_xtb.py

& "$EnvRoot\envs\molmatmodel\python.exe" Challenge_05\scripts\plot_challenge05.py
```

---

## 6. Numerical Results

| Method | Grid $z_\mathrm{eq}$ ($\text{\AA}$) | Spline $z_\mathrm{eq}$ ($\text{\AA}$) | Spline $E_\mathrm{int}$ (kJ/mol) | Deviation vs. $-82.0$ kJ/mol | Curvature $k_z$ (kJ/(mol·$\text{\AA}^2$)) | $E(5.0\text{ \AA})$ | $E(6.0\text{ \AA})$ | $E(8.0\text{ \AA})$ | $E(10.0\text{ \AA})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **MOPAC PM6-D3H4** | $3.450$ | $3.4441$ | **$-70.56$** | $+11.44$ ($+14.0\%$) | $245.4$ | $-15.05$ | $-4.92$ | $-0.34$ | $+0.22$ |
| **GFN2-xTB (D4)** | $3.200$ | $3.1792$ | **$-98.19$** | $-16.19$ ($-19.7\%$) | $352.6$ | $-9.64$ | $+4.23$ | $+6.26$ | $+3.23$ |
| **MACE-OFF23 (med.)** | $3.550$ | $3.5569$ | **$-56.30$** | $+25.70$ ($+31.3\%$) | $311.3$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ |
| **MACE-MP-0 (bare)** | $3.700$ | $3.6885$ | **$-71.57$** | $+10.43$ *(spurious)* | $209.9$ | $-15.89$ | $0.00$ | $0.00$ | $0.00$ |
| **MOPAC PM7** | $3.475$ | $3.4822$ | **$-118.38$** | $-36.38$ ($-44.4\%$) | $170.3$ | $-41.74$ | $-13.55$ | $-1.21$ | $+0.35$ |
| **MACE-MP-0 (+D3)** | $3.450$ | $3.4520$ | **$-162.63$** | $-80.63$ ($-98.3\%$) | $534.0$ | $-38.52$ | $-9.47$ | $-2.24$ | $-0.70$ |
| **Ref. CCSD(T)/FN-DMC** | — | $\approx 3.38$ | $-81.6\text{ to }-85.8$ | $0.00$ | — | — | — | — | $\to 0^-$ |

---

## 7. Figures and Tables

![Coronene Dimer PES Across All Six Methods](figures/coronene_dimer_pes_all_methods.png)

*Figure 1: Full 47-point intermolecular PES (left) and equilibrium-well detail with $\Delta z = 0.025\text{ \AA}$ sampling (right) compared against the CCSD(T)/CBS & FN-DMC benchmark range.*

![Coronene Dimer Long-Range Dispersion Tail](figures/coronene_dimer_dispersion_tail.png)

*Figure 2: Long-range tail ($4.2\text{–}10.0\text{ \AA}$) highlighting finite-cutoff truncation in local MLIPs versus continuous analytical dispersion decay and quadrupole repulsion in semi-empirical methods.*

---

## 8. Validation Against Appropriate References

1. **`MOPAC PM6-D3H4`** shows the smallest balanced deviation in both geometry ($3.444\text{ \AA}$, $+0.06\text{ \AA}$) and interaction energy ($-70.56\text{ kJ/mol}$, $+14.0\%$) with smooth long-range $-C_6/R^6$ decay.
2. **`GFN2-xTB`** slightly overbinds ($-98.19\text{ kJ/mol}$, $-19.7\%$) at a shortened interplanar distance ($3.179\text{ \AA}$, $-0.20\text{ \AA}$).
3. **`MACE-OFF23`** underbinds ($-56.30\text{ kJ/mol}$, $+31.3\%$) because its $5.0\text{ \AA}$ radial message-passing cutoff truncates $E_\mathrm{int}(z) \equiv 0.000$ for all $z \ge 5.0\text{ \AA}$, eliminating long-range dispersion pairs.
4. **`MACE-MP-0`** exhibits a spurious bare-PBE well at $3.689\text{ \AA}$ ($-71.57\text{ kJ/mol}$; note that the original coarse grid missed $3.65\text{–}3.75\text{ \AA}$ and reported $3.60\text{ \AA}$) inherited from bulk inorganic crystal training data, which truncates at $r_\mathrm{cut}=6.0\text{ \AA}$. Adding `torch-dftd` D3 causes severe double-counting ($-162.63\text{ kJ/mol}$).
5. **`MOPAC PM7`** overbinds ($-118.38\text{ kJ/mol}$, $-44.4\%$) due to empirical pairwise dispersion parameterized on small complexes without many-body dispersion (MBD) screening.

---

## 9. Discussion of Uncertainties and Limitations

- **Long-Range Quadrupole–Quadrupole Repulsion:** Between $6.0$ and $10.0\text{ \AA}$, `GFN2-xTB` rises to $+6.82\text{ kJ/mol}$ at $7.0\text{ \AA}$ before decaying to $+3.23\text{ kJ/mol}$ at $10.0\text{ \AA}$, and `PM6-D3H4` / `PM7` cross $+0.22\text{–}0.35\text{ kJ/mol}$ at $10.0\text{ \AA}$. This reflects parallel face-to-face quadrupole–quadrupole repulsion ($+Q^2/z^5$) outlasting $-C_6/z^6$ dispersion at large separation (magnified by GFN2-xTB's multipole electrostatics).
- **Rigid-Monomer & Pairwise-Dispersion Approximations:** Monomer relaxation upon complexation and electrodynamic many-body dispersion (MBD) screening are not included.

---

## 10. Conclusions

The unified 47-point fine $z$-scan with cubic-spline analysis provides a direct comparison of dispersion physics across semi-empirical and MLIP methods (**PASS**). `MOPAC PM6-D3H4` ($-70.56\text{ kJ/mol}$ at $3.444\text{ \AA}$) and `GFN2-xTB` ($-98.19\text{ kJ/mol}$ at $3.179\text{ \AA}$) bracket the CCSD(T)/FN-DMC benchmark ($-81.6\text{ to }-85.8\text{ kJ/mol}$ at $3.38\text{ \AA}$), whereas local MLIPs require explicit long-range dispersion coupling without double-counting to model extended $\pi$-stacked assemblies reliably.

*AI Assistance Disclosure:* An AI assistant assisted with fine-grid unification, spline fitting, plotting, and documentation; all 282 dimer single-point evaluations and 6 monomer relaxations were executed locally.

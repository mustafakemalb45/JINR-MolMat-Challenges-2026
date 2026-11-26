# Final Independent Scientific, Computational & Reproducibility Audit Report

- **Project:** `JINR-MolMat-Challenges-2026` — BLTP JINR Molecular & Materials Modeling School (20 November 2026)
- **Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)
- **Official Course Reference:** `Schools-on-Molecular-Materials-Modeling/Molecular-and-Materials-Modeling-2026-November` (`commit 7e295b80ffc7ee097865093b302a4637fbea3387`, verified clean and unmodified)
- **Audit Date:** 2026-11-26 (Updated after External Peer Review of `JINR_MolMat_Challenges_2026_FINAL_REVIEW.zip`)
- **Final Submission Package:** `D:\JINR-MolMat-2026\JINR_MolMat_Challenges_2026_SUBMISSION.zip`

---

## 1. Executive Classification Matrix

| Component / Challenge | Classification | Justification |
| :--- | :---: | :--- |
| **Challenge 01** (Environment & GPU Verification) | **PARTIALLY COMPLETED — NWChem BLOCKED** | Native Blackwell RTX 5090 (`sm_120`) FP64 parity, `MACE-OFF23`, `MACE-MP-0+D3`, `MOPAC 23.2.5`, `xTB 6.7.1`, and additional `PySCF 2.15.1+D3(BJ)` all **PASS**. Mandatory `NWChem` (plus optional `Quantum ESPRESSO` and `ALIGNN/DGL`) is **BLOCKED** on native `win-64` without WSL2. `PySCF` is an additional native backend, not evidence of `NWChem` execution. |
| **Challenge 02** (Ethane Combustion Enthalpy) | **PARTIALLY COMPLETED — NWChem BLOCKED** | `MACE-MP-0+D3`, `MOPAC PM7` (ref & raw $\mathrm{O_2}$), `GFN2-xTB`, and additional `PySCF B3LYP/6-311++G**` all **PASS** (`16/16` Eckart-projected `n_imag = 0`). Mandatory `NWChem` is **BLOCKED** on native `win-64` (Linux/WSL2 script preserved; `PySCF` is an additional alternative, not a substitute for `NWChem`). |
| **Challenge 03** (Propene Hydrogenation Enthalpy) | **PASS** | All 3 required methods (`MACE-OFF23`, `MOPAC PM7`, `GFN2-xTB`) **PASS** (`9/9` Eckart-projected `n_imag = 0`), propene `C3H6_Cs` isomer verified, both raw and reference $\mathrm{H_2}$ MOPAC results preserved, NIST/ATcT references verified to $0.03\text{ kJ/mol}$. |
| **Challenge 04** (Diels–Alder: Acrylonitrile + PySCF Parent) | **PASS WITH LIMITATIONS** | All `15/15` optimizations (`04a` + `04b`) verified with `n_imag = 0` under analytical Eckart Hessian projection. Clean `VV10=OFF` `ωB97M-D3(BJ)/def2-QZVP` (`-170.87 kJ/mol`, `-2.50%`) **PASS**. Limitations: 4-cyanocyclohexene lacks a NIST WebBook gas-phase $\Delta_f H^\circ$ entry (attributed to course README), conformational sampling is limited to `eq`/`ax` half-chair conformers, and the covalent-fragment ghost-basis test is a model-dependent diagnostic estimate rather than an exact BSSE/BSIE decomposition. |
| **Challenge 05** (Coronene Dimer Dispersion Scan) | **PASS WITH LIMITATIONS** | All 6 methods $\times$ 47 fine $z$-points converged with reproducible cubic-spline minima. Limitations: constrained 1D rigid-monomer slip-stacked scan ($\Delta x = 1.42\text{ \AA}$) rather than unconstrained 216-DOF global optimization, and mechanistic attributions of `MACE-MP-0+D3` overbinding and `GFN2-xTB`'s long-range positive barrier are qualified interpretations without explicit EDA. |
| **Challenge 06** (Liquid Water NVT MD) | **PASS WITH LIMITATIONS** | All 4 instructor-required runs (preserved unmodified) + 1 supplemental 10 ps audit run executed cleanly on GPU with exact COM conservation, exact periodic unwrapping, sound RDF normalization, and synchronized dual coordination numbers (`n_coord_OO_r330A` and `n_coord_OO_rmin1`). Limitations: instructor's 0.50 ps equilibration leaves $-0.15\text{ to }-0.63\text{ eV}$ $E_\mathrm{pot}$ drift, 2–4 ps strongly damped trajectories remain subdiffusive ($\alpha_\mathrm{MO} = 0.55\text{–}0.86$), and Yeh–Hummer uses experimental viscosity rather than computed model viscosity. |
| **Software Backends: `NWChem`, `QE`, `ALIGNN/DGL`** | **BLOCKED** | Verified native `win-64` unavailability / ABI incompatibility without unauthorized WSL2 installation or system modification. |
| **Unresolved Scientific / Execution Failures** | **NONE (`0 FAIL`)** | All identified issues from both internal and external peer reviews have been resolved cleanly. |

---

## 2. Targeted External Peer-Review Corrections Applied

1. **Analytical Eckart Translational/Rotational Hessian Projection (`40/40` Species Revalidated):**
   - Replaced all array-index mode slicing (`vib_energies[n_tr:]` / `vib_e[6:]`) across all 11 Challenge 02–04 scripts with exact analytical Eckart translational/rotational mass-weighted Hessian projection ([hessian_eckart.py](hessian_eckart.py)).
   - Revalidated all 40 preserved optimized geometries ([revalidate_hessians_eckart.py](revalidate_hessians_eckart.py) $\to$ [eckart_hessian_revalidation_all40.json](eckart_hessian_revalidation_all40.json)), preserving the complete signed $3N$ unprojected spectrum, rigid-body subspace spectrum, and internal projected spectrum for every species.
   - **Verified Outcome:** **40 / 40 species exhibit zero negative internal vibrational modes** (`n_imag_internal_all = 0`, `n_imag_internal_genuine = 0`; lowest internal mode $+51.85\text{ cm}^{-1}$). Rigid-body numerical noise (up to $\pm 59\text{ cm}^{-1}$ in MACE/MOPAC and $\pm 48\text{ cm}^{-1}$ in PySCF grid noise) is cleanly isolated from internal vibrations.
   - **Technical Finding & Synchronized xTB CLI Thermochemistry Correction:** Revalidation uncovered an upstream `xtb-python 22.1` coordinate-plane Hessian asymmetry bug ($|H - H^T| \approx 1\text{–}5\text{ eV/\AA}^2$ when atoms lie on exact $x=0$ or $y=0$ planes). All three primary xTB thermochemistry scripts (`ethane_combustion_xtb.py`, `propene_hydrogenation_xtb.py`, `diels_alder_acrylonitrile_xtb.py`) have now been synchronized with `xtb_cli_cartesian_hessian` + `analyze_hessian_eckart` in `hessian_eckart.py`. Recalculating ZPE and $298.15\text{ K}$ thermal enthalpies directly from the validated `xtb 6.7.1 CLI` Eckart frequencies without repeating optimizations ([xtb_cli_eckart_thermochemistry_corrections.json](xtb_cli_eckart_thermochemistry_corrections.json)) yields small shifts while leaving all original outputs preserved:
     - Challenge 02: $-2174.86 \to -2174.46\text{ kJ/mol}$ ($\Delta = +0.40\text{ kJ/mol}$; $\Delta\mathrm{ZPE}: -9.69 \to -8.06$, $\Delta H_\mathrm{therm}: +8.09 \to +6.87$).
     - Challenge 03: $-164.44 \to -165.23\text{ kJ/mol}$ ($\Delta = -0.79\text{ kJ/mol}$; $\Delta\mathrm{ZPE}: +43.56 \to +41.71$, $\Delta H_\mathrm{therm}: -8.79 \to -7.73$).
     - Challenge 04a: $-256.42 \to -256.40\text{ kJ/mol}$ (`eq`, $\Delta = +0.01\text{ kJ/mol}$; Boltz.: $-256.12 \to -256.11\text{ kJ/mol}$; $\Delta\mathrm{ZPE}: +24.19 \to +26.08$, $\Delta H_\mathrm{therm}: -5.22 \to -7.10$).
2. **Water Coordination Number Consistency Synchronized (No MD Rerun):**
   - Resolved the discrepancy between `water_md_challenge_summary.json` (which originally integrated to each run's noisy first minimum $r_{\min,1} \in [3.42, 3.82]\text{ \AA}$, giving `5.046, 6.995, 7.361, 6.182`) and `Challenge_06/README.md` (which integrated to the fixed $3.30\text{ \AA}$ cutoff, giving `4.534, 4.468, 4.356, 4.570`).
   - Updated `run_water_md_challenge.py`, `water_md_challenge_summary.json`, `plot_challenge06.py`, regenerated `water_md_partial_rdfs_8000.png`, and synchronized all READMEs/tables to store and report **both** explicitly named quantities: `n_coord_OO_r330A` (`4.453 ± 0.090` 3×4k mean; `4.570` for 8k) and `n_coord_OO_rmin1` (`6.467 ± 1.244` 3×4k mean; `6.182` for 8k).
3. **Qualified BSSE/BSIE Interpretation (Challenge 04b):**
   - Removed definitive claims that exactly 30% BSSE and 70% BSIE were proven. The covalently fragmented cyclohexene UKS triplet ghost-basis test ($-12.27 \to -3.04\text{ kJ/mol}$, change $+9.22\text{ kJ/mol}$) is explicitly framed as a **model-dependent diagnostic estimate** suggesting that intrinsic basis-set incompleteness also contributes substantially to the $+30.5\text{ to }+31.4\text{ kJ/mol}$ `def2-SVP → def2-TZVP` shift.
4. **Qualified Dispersion & Long-Range Interpretations (Challenge 05):**
   - Updated `plot_challenge05.py`, regenerated both Challenge 05 figures (`coronene_dimer_pes_all_methods.png`, `coronene_dimer_dispersion_tail.png`), and revised `Challenge_05/README.md` so that `MACE-MP-0+D3` overbinding ($-162.63\text{ kJ/mol}$) and `GFN2-xTB`'s positive long-range feature ($+6.82\text{ kJ/mol}$ at $7.0\text{ \AA}$) are presented as scientifically qualified interpretations rather than decomposition-proven facts.
5. **Portable Environment Specifications:**
   - Removed all absolute Windows paths and `prefix:` entries from [environment.yml](environment.yml) and [environment_qm_backends.yml](environment_qm_backends.yml), renamed environments to portable `molmatmodel` and `qm_backends`, cleaned Conda build-artifact `file:///` paths from [requirements.txt](requirements.txt), and explicitly documented `--index-url https://download.pytorch.org/whl/cu128` in `requirements.txt`, `environment.yml`, and [REPRODUCIBILITY.md](REPRODUCIBILITY.md).
6. **Accurate Official Completion Status for `NWChem`:**
   - Reclassified Challenges 01 and 02 explicitly as **`PARTIALLY COMPLETED — NWChem BLOCKED`** throughout all READMEs, tracker, validation reports, Turkish guide, and email draft, stating clearly that `PySCF` is an additional native DFT reference and not evidence of `NWChem` execution.
7. **Simplified Instructor Email & Neutral Terminology:**
   - Streamlined `INSTRUCTOR_SUBMISSION_EMAIL_DRAFT.md` to a concise summary, repository URL placeholder, transparent `NWChem` limitation, and AI assistance disclosure.
   - Removed remaining overstatements, typos (`ConstrainedPES` $\to$ `Constrained PES`), and unverified global-minimum claims.

---

## 3. Summary of Earlier 16-Point Audit Verification (Preserved)

- **Official Repository Integrity:** `Molecular-and-Materials-Modeling-2026-November` verified clean at `commit 7e295b80ffc7ee097865093b302a4637fbea3387`.
- **Direct Raw-Output Arithmetic:** All Challenges 02–04 stoichiometric sums match raw JSON species totals to $< 10^{-6}\text{ kJ/mol}$.
- **GFN2-xTB Spin Audit:** Verified `xtb-python` reads `initial_magnetic_moments` (`[1.0, 1.0]` matching `xtb CLI --uhf 2`); spin-restricted open-shell GFN2-xTB places triplet $\mathrm{O_2}$ $+6.92\text{ kJ/mol}$ above singlet, while the $-52.23\%$ combustion bias is intrinsic to tight-binding parameterization.
- **PySCF LibXC & `VV10=OFF` Verification:** Confirmed `wb97m_v` and `wb97x_v` enable VV10 by default in PySCF; audited `diels_alder_cyclohexene_pyscf_audit.py` explicitly disables VV10 (`E_nlc = 0.0`) for all D3(BJ) variants (`ωB97M-D3(BJ)/def2-QZVP = -170.87 kJ/mol`, `-2.50%`).
- **NIST / ATcT / DOI Verification:** Verified 4-cyanocyclohexene (`CAS 100-45-8`) has no NIST WebBook gas-phase $\Delta_f H^\circ$ entry (attributed strictly to `exercise_04/README.md`), verified ATcT/NIST values, and verified all literature DOIs across Challenges 05 and 06.
- **Challenge 06 MD Supplemental Audit:** Original 4 runs preserved unmodified; supplemental 10 ps low-friction diagnostic (`audit_eq4000_prod16000_gamma0001`) confirmed pre-MD geometry minimization is required before weak-friction production MD.

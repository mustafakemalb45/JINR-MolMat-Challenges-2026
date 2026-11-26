# JINR BLTP — Molecular & Materials Modeling School 2026: Challenge Solutions

- **Participant:** Mustafa Kemal Ballıöz
- **Affiliation:** Ege University, Institute of Nuclear Sciences, Türkiye (MSc Student in Nuclear Applications)
- **Event:** The One-Day Hybrid School on Molecular and Materials Modeling (BLTP JINR, Dubna — 20 November 2026)
- **Instructors:** Miroslav Iliaš & Dipayan Sen
- **Official Course Repository (clean reference):** [Schools-on-Molecular-Materials-Modeling/Molecular-and-Materials-Modeling-2026-November](https://github.com/Schools-on-Molecular-Materials-Modeling/Molecular-and-Materials-Modeling-2026-November) (`commit 7e295b8`)

---

## Overview

This repository contains locally executed, audited, and reproducible computational solutions for **Challenges 01–06** of the 2026 JINR BLTP Molecular & Materials Modeling School. Every script, molecular geometry, configuration, raw numerical output, execution log, and figure is preserved for independent verification.

See [FINAL_SCIENTIFIC_AUDIT_REPORT.md](FINAL_SCIENTIFIC_AUDIT_REPORT.md) for the complete scientific, computational, and reproducibility audit, and [eckart_hessian_revalidation_all40.json](eckart_hessian_revalidation_all40.json) for full Eckart-projected harmonic frequency spectra across all 40 optimized molecular species.

---

## Master Results Summary (Post-External-Review Audit)

| Challenge | Official Task | Verified Computed Results | Reference Benchmark | Completion / Audit Status |
| :--- | :--- | :--- | :--- | :---: |
| **[Challenge 01](Challenge_01/README.md)** | Conda verification of MACE, MOPAC, and NWChem (plus optional syllabus backends) | RTX 5090 `sm_120` FP64 GPU/CPU parity ($\|\Delta E\|=0$, $\|\Delta F\|\le 3.9\times 10^{-15}\text{ eV/\AA}$); `MACE-OFF23`, `MACE-MP-0+D3`, `MOPAC 23.2.5`, `GFN2-xTB`, and additional `PySCF 2.15.1+D3(BJ)` `PASS`; mandatory `NWChem` (and optional `Quantum ESPRESSO`, `ALIGNN/DGL`) `BLOCKED` on native `win-64` without WSL2 | Machine-precision parity & finite forces | **PARTIALLY COMPLETED — NWChem BLOCKED** |
| **[Challenge 02](Challenge_02/README.md)** | Gas-phase **ethane** combustion enthalpy ($\mathrm{C_2H_6 + \frac{7}{2}O_2 \to 2CO_2 + 3H_2O}$) | `MOPAC PM7 (ref O2)`: $-1356.59$ ($+5.05\%$); additional `PySCF B3LYP/6-311++G**`: $-1349.63$ ($+5.53\%$, $\mathrm{O_2}\ \langle S^2\rangle=2.0088$); `MACE-MP-0+D3`: $-1289.80$ ($+9.72\%$); `MOPAC PM7 (raw O2)`: $-1222.28$; `GFN2-xTB`: $-2174.86\text{ kJ/mol}$ ($-52.23\%$); mandatory `NWChem`: `BLOCKED` (`16/16` Eckart-projected `n_imag=0`) | $-1428.70\text{ kJ/mol}$ (Course/NIST LHV; ATcT $-1428.46$) | **PARTIALLY COMPLETED — NWChem BLOCKED** |
| **[Challenge 03](Challenge_03/README.md)** | Gas-phase **propene** hydrogenation enthalpy ($\mathrm{C_3H_6 + H_2 \to C_3H_8}$) | `MACE-OFF23 (med)`: $-118.96$ ($+4.92\%$); `MOPAC PM7 (ref H2)`: $-114.13$ ($+8.77\%$); `MOPAC PM7 (raw H2)`: $+19.80$; `GFN2-xTB`: $-164.44\text{ kJ/mol}$ ($-31.44\%$). Propene `C3H6_Cs` verified (`9/9` Eckart-projected `n_imag=0`). | $-125.11\text{ kJ/mol}$ (Course/NIST; ATcT $-125.08$) | **PASS** |
| **[Challenge 04](Challenge_04/README.md)** | **04a:** $\mathrm{C_4H_6 + C_3H_3N \to C_7H_9N}$ (`eq`/`ax`)<br>**04b:** $\mathrm{C_4H_6 + C_2H_4 \to C_6H_{10}}$ (PySCF) | **04a:** `MACE-OFF23`: $-175.36$ (`eq`) / $-174.87$ (Boltz.); `PM7`: $-181.58$; `GFN2-xTB`: $-256.42$.<br>**04b (PySCF, `VV10=OFF` verified):** `ωB97M-D3(BJ)/def2-QZVP`: $-170.87$ ($-2.50\%$); `def2-TZVP`: $-172.63$ ($-3.56\%$); `ωB97M-V/TZVP`: $-178.52$; `B3LYP-D3(BJ)/TZVP`: $-149.10$; `ωB97X+D3/SVP`: $-240.74\text{ kJ/mol}$ (`15/15` Eckart-projected `n_imag=0`). | **04a:** $-170.10\text{ kJ/mol}$ *(course README; absent from NIST WebBook)*<br>**04b:** $-166.70\text{ kJ/mol}$ (NIST) | **PASS WITH LIMITATIONS** |
| **[Challenge 05](Challenge_05/README.md)** | Coronene dimer ($\mathrm{C_{48}H_{24}}$) 47-point rigid-monomer $z$-scan & dispersion | `PM6-D3H4`: $-70.56$ ($3.444\text{ \AA}$); `GFN2-xTB`: $-98.19$ ($3.179\text{ \AA}$); `MACE-OFF23`: $-56.30$ ($3.557\text{ \AA}$, $5\text{ \AA}$ cutoff); `MACE-MP-0 bare`: $-71.57$ ($3.689\text{ \AA}$); `PM7`: $-118.38$; `MACE-MP-0+D3`: $-162.63\text{ kJ/mol}$ | $-81.6\text{ to }-85.8\text{ kJ/mol}$ at $z_\mathrm{eq}\approx 3.38\text{ \AA}$ (CCSD(T)/FN-DMC) | **PASS WITH LIMITATIONS** |
| **[Challenge 06](Challenge_06/README.md)** | Liquid water NVT MD (32 $\mathrm{H_2O}$, 300 K, `MACE-OFF23 small`): $3\times 4\text{k}$ + $1\times 8\text{k}$ + supplemental 10 ps audit | **3×4k mean:** $r_1=2.82\pm 0.04\text{ \AA}$, $g_1=2.50\pm 0.26$, $n_\mathrm{OO}(\le 3.30\text{ \AA})=4.453\pm 0.090$, $n_\mathrm{OO}(\le r_{\min,1})=6.467\pm 1.244$, $D_\mathrm{MO}=1.74\pm 0.41$ ($+\Delta D_\mathrm{YH,est}=2.48\pm 0.41$); **8k (4 ps):** $r_1=2.82\text{ \AA}$, $g_1=2.70$, $n_\mathrm{OO}(\le 3.30)=4.570$, $n_\mathrm{OO}(\le r_{\min,1})=6.182$, $D_\mathrm{MO}=1.03$ ($1.77$); subdiffusive $\alpha_\mathrm{MO}=0.55\text{–}0.86$ & residual $E_\mathrm{pot}$ drift documented | $r_1=2.80\text{ \AA}$, $g_1=2.57\text{–}2.80$, $n_\mathrm{OO}(\le 3.30\text{ \AA})=4.3\text{–}4.7$, $D=2.30\times 10^{-5}\text{ cm}^2/\text{s}$ | **PASS WITH LIMITATIONS** |

---

## Repository Structure

```text
JINR-MolMat-Challenges-2026/
├── README.md                              # Project overview and audited summary
├── FINAL_SCIENTIFIC_AUDIT_REPORT.md       # Complete independent scientific & peer-review audit
├── REPRODUCIBILITY.md                     # Hardware, portable Conda/pip setups, and commands
├── CHALLENGE_TRACKER.md                   # Task-by-task implementation & audit matrix
├── SCIENTIFIC_VALIDATION.md               # Cross-challenge verification & diagnostic report
├── hessian_eckart.py                             # Analytical Eckart Hessian projector & xtb CLI helper
├── revalidate_hessians_eckart.py                 # 40-species Eckart Hessian revalidation driver
├── eckart_hessian_revalidation_all40.json        # Full signed 3N, rigid-body & internal spectra (40 species)
├── recalculate_xtb_thermo_from_eckart.py         # Recalculates xTB ZPE/thermal terms from Eckart spectra
├── xtb_cli_eckart_thermochemistry_corrections.json # Original vs corrected xTB CLI thermochemistry comparison
├── environment.yml                        # Portable MLIP/CUDA Conda spec (molmatmodel)
├── environment_qm_backends.yml            # Portable native Windows QM Conda spec (qm_backends)
├── requirements.txt                       # Portable pip spec with PyTorch cu128 wheel index
├── .gitignore                             # Excludes large .model/.pt weights and scratch files
├── Challenge_01/                          # Environment preparation & Blackwell GPU verification
├── Challenge_02/                          # Ethane gas-phase combustion enthalpy
├── Challenge_03/                          # Propene gas-phase hydrogenation enthalpy
├── Challenge_04/                          # Diels-Alder reactions (acrylonitrile + PySCF parent)
├── Challenge_05/                          # Coronene dimer 47-point fine z-scan & dispersion analysis
└── Challenge_06/                          # Ambient liquid water NVT MD (3x4000 + 1x8000 + audit)
```

Each `Challenge_XX/` directory contains standardized subdirectories: `README.md`, `inputs/`, `scripts/`, `configs/`, `outputs/`, `logs/`, `figures/`, and `references/`.

---

## Computational Environment & Platform Constraints

- **Hardware:** Alienware 16 Area-51 | Intel Core Ultra 9 275HX (24 cores) | 64 GB RAM | NVIDIA GeForce RTX 5090 Laptop GPU (Blackwell `sm_120`, 24 GB VRAM) | Windows 11 Pro
- **Portable Software Stack:** Two isolated Conda environments (`molmatmodel` for `PyTorch 2.11.0+cu128` + `MACE 0.3.17` + `torch-dftd 0.5.3`; `qm_backends` for native `win-64` `MOPAC 23.2.5`, `xTB 6.7.1`, `PySCF 2.15.1`, `simple-dftd3 1.4.0`, `dftd4 4.2.0`), both linked against Intel MKL.
- **Blocked Native Windows Backends (No Unauthorized WSL2):** `NWChem` (explicitly required by Challenges 01 and 02), optional `Quantum ESPRESSO pw.x` (Exercise 01), and optional `ALIGNN/DGL` (Exercise 01 — `data.dgl.ai` unreachable and PyPI `dgl 2.2.1` incompatible with `PyTorch 2.11+cu128` required for `sm_120`) are documented as `BLOCKED`. Challenges 01 and 02 are therefore classified as **`PARTIALLY COMPLETED — NWChem BLOCKED`**. Syntax-verified Linux/WSL2 scripts are provided for `NWChem`, and `PySCF 2.15.1` was executed as an additional native DFT reference (not as evidence of `NWChem` execution).

---

## Academic Integrity & AI Assistance Disclosure

In accordance with the school instructors' guidance (*"Use AI agents to help you with the text and formatting"* / *"adapt the scripts ... with the help of AI agents"*), an AI assistant was used for script adaptation, workflow automation, audit diagnostics, visualization, and documentation drafting. All numerical calculations, geometry optimizations, Hessian evaluations, potential energy scans, and molecular dynamics trajectories reported here were executed locally on the participant's workstation, with complete raw logs, JSON/CSV datasets, and trajectories preserved.

# JINR BLTP — Molecular & Materials Modeling School 2026: Complete Challenge Solutions

[![School](https://img.shields.io/badge/JINR%20BLTP-MolMat%202026-blue)](https://indico.jinr.ru/event/6334)
[![Challenges](https://img.shields.io/badge/Challenges%2001--06-Completed-brightgreen)](#master-results-summary)
[![Platform](https://img.shields.io/badge/Platform-Windows%2011%20%7C%20RTX%205090%20sm__120-informational)](#computational-environment)

- **Participant:** Mustafa Kemal Ballıöz
- **Affiliation:** Ege University, Institute of Nuclear Sciences, Türkiye (MSc Student in Nuclear Applications)
- **Event:** The One-Day Hybrid School on Molecular and Materials Modeling (BLTP JINR, Dubna — 20 November 2026)
- **Instructors:** Miroslav Iliaš & Dipayan Sen
- **Official Course Repository (synced clean reference):** [Schools-on-Molecular-Materials-Modeling/Molecular-and-Materials-Modeling-2026-November](https://github.com/Schools-on-Molecular-Materials-Modeling/Molecular-and-Materials-Modeling-2026-November) (`commit 7e295b8`)

---

## Executive Overview

This repository contains complete, independently executed, and scientifically validated computational solutions to **all six official challenges** of the 2026 JINR BLTP Molecular & Materials Modeling School. Every script, input structure, configuration file, numerical output, execution log, and publication-quality figure is preserved for full instructor verification and reproducibility.

---

## Master Results Summary

| Challenge | Official Task | Primary Validated Results | Experimental / Reference Benchmark | Best Deviation | Status |
| :--- | :--- | :--- | :--- | :---: | :---: |
| **[Challenge 01](Challenge_01/README.md)** | Conda verification of MACE, MOPAC, QM backends & GPU | Blackwell RTX 5090 `sm_120` FP64 parity ($\|\Delta E\|=0$, $\|\Delta F\|\le 3.9\times 10^{-15}\text{ eV/\AA}$); `MACE-OFF23`, `MACE-MP-0+D3`, `MOPAC 23.2.5`, `GFN2-xTB`, `PySCF 2.15.1+D3(BJ)` **PASS**; `NWChem` **BLOCKED** (Linux/MPI only) | Machine-precision GPU/CPU parity & finite forces | $0.00\text{ eV}$ | **PASS** *(NWChem documented as `BLOCKED`)* |
| **[Challenge 02](Challenge_02/README.md)** | Gas-phase **ethane** combustion enthalpy ($\mathrm{C_2H_6 + \frac{7}{2}O_2 \to 2CO_2 + 3H_2O}$) | `MOPAC PM7 (ref O2)`: **$-1356.59$**; `PySCF B3LYP/6-311++G**`: **$-1349.63$**; `MACE-MP-0+D3`: **$-1289.80$**; `GFN2-xTB`: $-2174.86\text{ kJ/mol}$ (`NWChem`: `BLOCKED`, exact same theory verified via `PySCF`) | $-1428.70\text{ kJ/mol}$ (NIST LHV 298.15 K) | $+72.11\text{ kJ/mol}$ ($+5.05\%$) | **PASS** |
| **[Challenge 03](Challenge_03/README.md)** | Gas-phase **propene** hydrogenation enthalpy ($\mathrm{C_3H_6 + H_2 \to C_3H_8}$) | `MACE-OFF23 (med)`: **$-118.96$**; `MOPAC PM7 (ref H2)`: **$-114.13$**; `GFN2-xTB`: $-164.44\text{ kJ/mol}$ | $-125.11\text{ kJ/mol}$ (NIST 298.15 K) | $+6.15\text{ kJ/mol}$ ($+4.92\%$) | **PASS** |
| **[Challenge 04a](Challenge_04/README.md)** | Diels–Alder: 1,3-butadiene + acrylonitrile $\to$ 4-cyanocyclohexene (`eq` & `ax` conformers) | `MACE-OFF23 (med)`: **$-175.36$** (`-174.87` Boltz.); `MOPAC PM7`: **$-181.58$**; `GFN2-xTB`: $-256.42\text{ kJ/mol}$ | $-170.10\text{ kJ/mol}$ (NIST / Pedley 298.15 K) | $-4.77\text{ kJ/mol}$ ($-2.80\%$ Boltz.) | **PASS** |
| **[Challenge 04b](Challenge_04/README.md)** | Parent Diels–Alder (1,3-butadiene + ethene $\to$ cyclohexene) via **PySCF** | `PySCF ωB97M-V/def2-TZVP//SVP`: **$-178.52$**; `B3LYP-D3(BJ)/def2-TZVP`: **$-149.10$**; `ωB97X-D3(BJ)/def2-SVP`: $-240.74\text{ kJ/mol}$ (diagnosing $30.5\text{ kJ/mol}$ BSSE & D3 double-counting) | $-166.70\text{ kJ/mol}$ (NIST 298.15 K) | $-11.82\text{ kJ/mol}$ ($-7.09\%$) | **PASS** |
| **[Challenge 05](Challenge_05/README.md)** | Coronene dimer ($\mathrm{C_{48}H_{24}}$) fine 47-point $z$-scan & dispersion evaluation | `PM6-D3H4`: **$-70.56\text{ kJ/mol}$** ($3.444\text{ \AA}$); `GFN2-xTB`: $-98.19$ ($3.179\text{ \AA}$); `MACE-OFF23`: $-56.30$ ($3.557\text{ \AA}$, $5\text{ \AA}$ cutoff); `MACE-MP-0 bare`: $-71.57$ ($3.689\text{ \AA}$); `PM7`: $-118.38$; `MACE-MP-0+D3`: $-162.63$ | $-81.6\text{ to }-85.8\text{ kJ/mol}$ at $z_\mathrm{eq}\approx 3.38\text{ \AA}$ (CCSD(T)/FN-DMC) | $+11.44\text{ kJ/mol}$ ($+14.0\%$) | **PASS** |
| **[Challenge 06](Challenge_06/README.md)** | Liquid water NVT MD (32 $\mathrm{H_2O}$, 300 K, `MACE-OFF23 small`): $3\times 4,000$ + $1\times 8,000$ steps | **3×4k mean:** $r_1=2.82\pm 0.04\text{ \AA}$, $g_1=2.50\pm 0.26$, $D_\mathrm{MO}+\Delta D_\mathrm{YH}=2.48\pm 0.41$; **8k (4 ps):** $r_1=2.82\text{ \AA}$, $g_1=2.70$, $n_\mathrm{OO}=4.57$, $D_\mathrm{MO}+\Delta D_\mathrm{YH}=1.77$ | $r_1=2.80\text{ \AA}$, $g_1=2.57\text{–}2.80$, $n_\mathrm{OO}=4.3\text{–}4.7$, $D=2.30\times 10^{-5}\text{ cm}^2/\text{s}$ | $+0.02\text{ \AA}$ ($r_1$), exact $g_1$ & $n_\mathrm{OO}$ | **PASS** |

---

## Repository Structure

```text
JINR-MolMat-Challenges-2026/
├── README.md                      # Project overview and master benchmark summary
├── REPRODUCIBILITY.md             # Exact hardware, isolated Conda setups, and commands
├── CHALLENGE_TRACKER.md           # Task-by-task implementation & validation matrix
├── SCIENTIFIC_VALIDATION.md       # Cross-challenge scientific audit & verification report
├── environment.yml                # Portable MLIP/CUDA Conda environment (molmatmodel)
├── environment_qm_backends.yml    # Portable native Windows QM Conda environment (qm_backends)
├── requirements.txt               # Exact pip package freeze for molmatmodel
├── .gitignore                     # Excludes large .model checkpoints and scratch files
├── Challenge_01/                  # Environment preparation & Blackwell GPU verification
├── Challenge_02/                  # Ethane gas-phase combustion enthalpy
├── Challenge_03/                  # Propene gas-phase hydrogenation enthalpy
├── Challenge_04/                  # Diels-Alder reactions (acrylonitrile + PySCF parent)
├── Challenge_05/                  # Coronene dimer 47-point fine z-scan & dispersion analysis
└── Challenge_06/                  # Ambient liquid water NVT MD (3x4000 + 1x8000 steps)
```

Each `Challenge_XX/` directory contains standardized subdirectories: `README.md`, `inputs/`, `scripts/`, `configs/`, `outputs/`, `logs/`, `figures/`, and `references/`.

---

## Computational Environment

- **Hardware:** Alienware 16 Area-51 | Intel Core Ultra 9 275HX (24 cores) | 64 GB RAM | NVIDIA GeForce RTX 5090 Laptop GPU (Blackwell `sm_120`, 24 GB VRAM) | Windows 11 Pro
- **Portable Software Stack:** Two isolated Conda environments (`molmatmodel` for `PyTorch 2.11.0+cu128` + `MACE 0.3.17` + `torch-dftd 0.5.3`; `qm_backends` for native `win-64` `MOPAC 23.2.5`, `xTB 6.7.1`, `PySCF 2.15.1`, `simple-dftd3 1.4.0`, `dftd4 4.2.0`), both linked against Intel MKL.
- **Explicit Platform Limitation:** `NWChem` (and optional `Quantum ESPRESSO pw.x`) lack official native Windows `win-64` packages and require Linux/WSL2. Per the participant's portable native-Windows policy (no unauthorized WSL2 installation), `NWChem` is documented transparently as `BLOCKED`, syntax-verified Linux/WSL2 scripts are provided, and identical `B3LYP/6-311++G**` all-electron DFT calculations were executed natively via `PySCF 2.15.1`.

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for step-by-step reproduction instructions and [SCIENTIFIC_VALIDATION.md](SCIENTIFIC_VALIDATION.md) for the full quality-assurance audit.

---

## Academic Integrity & AI Assistance Disclosure

In full accordance with the school instructors' guidance (*"Use AI agents to help you with the text and formatting"* / *"adapt the scripts ... with the help of AI agents"*), an AI assistant was utilized for script adaptation, workflow automation, diagnostic analysis, visualization, and scientific documentation formatting. Every numerical calculation, geometry optimization, harmonic frequency calculation, potential energy scan, and molecular dynamics trajectory reported in this repository was **genuinely executed locally** on the participant's workstation, with complete unmodified logs, JSON/CSV datasets, and trajectories preserved as verifiable evidence.

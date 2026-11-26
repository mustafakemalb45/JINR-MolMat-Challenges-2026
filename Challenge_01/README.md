# Challenge 01 — Computational Environment Preparation and Verification

**Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)  
**School:** JINR BLTP One-Day Hybrid School on Molecular and Materials Modeling (20 November 2026)  
**Instructors:** Miroslav Iliaš & Dipayan Sen  
**Completion Status:** `PARTIALLY COMPLETED — NWChem BLOCKED` *(All native Windows backends verified and passing; mandatory `NWChem` check and optional `Quantum ESPRESSO` / `ALIGNN` / `DGL` are `BLOCKED` on native `win-64` without WSL2. `PySCF` is verified as an additional native DFT backend, not as evidence of `NWChem` execution.)*

---

## 1. Official Challenge Requirements

From `exercise_01/README.md` in the official course repository (`commit 7e295b8`):

> *"Redo all the checks within conda; check MACE, MOPAC, and NWChem as shown in the recording."*

Additional software components referenced in the course documentation (`exercise_01/` and official syllabus): `ASE`, `MOPAC`, `NWChem`, `xTB`, `Quantum ESPRESSO (pw.x)`, `PySCF`, `torch-dftd`, `MACE`, `ALIGNN`, and `DGL`.

---

## 2. Scientific Background

Atomistic modeling relies on multiple computational backends spanning semi-empirical quantum mechanics (`MOPAC`, `GFN2-xTB`), all-electron hybrid DFT (`PySCF`, `NWChem`), plane-wave periodic DFT (`Quantum ESPRESSO`), and equivariant machine-learned interatomic potentials (`MACE`, `ALIGNN-FF`). Before running production thermochemistry or molecular dynamics, every installed backend must be verified on a reference molecule ($\mathrm{H_2O}$) for finite energies, consistent analytical/autograd forces, BLAS/LAPACK numerical stability, and CPU-vs-GPU consistency.

---

## 3. Computational Methodology

To preserve native Windows 11 portability without modifying the global `PATH`, installing WSL2, or breaking pre-existing CUDA wheels, two isolated portable Conda environments are maintained under `<PROJECT_ROOT>\envs\` (`D:\JINR-MolMat-2026\envs\` on the reference workstation):

1. **`molmatmodel` (MLIP & GPU environment):** `Python 3.11.18`, `PyTorch 2.11.0+cu128` (native Blackwell `sm_120` support), `mace-torch 0.3.17`, `torch-dftd 0.5.3`, `ASE 3.29.0`, `SciPy 1.17.1`, and MKL-linked `NumPy 2.4.6`. Verified via `scripts/check_mlip_gpu.py` (FP64 matmul/autograd parity, ASE classical calculators, and MACE CPU-vs-GPU parity on $\mathrm{H_2O}$).
2. **`qm_backends` (Native Windows QM environment):** `Python 3.11.18`, `mopac 23.2.5`, `xtb 6.7.1`, `xtb-python 22.1`, `pyscf 2.15.1` (`libcint 6.2.1`, `libxc 7.1.2`), `dftd3-python 1.4.0` (`simple-dftd3`), `dftd4-python 4.2.0`, `ASE 3.29.0`, and `libblas=*=*mkl`. Verified via `scripts/check_qm_backends.py` (ASE + standalone `mopac.exe`, `GFN2-xTB`, `PySCF B3LYP/6-31G*`, and `PySCF + simple-dftd3`).

---

## 4. Software and Model Versions & Native Windows Audit Status

| Backend | Version / Source | Environment | Required By | Audit Classification | Notes |
| :--- | :--- | :--- | :--- | :---: | :--- |
| **Python / ASE / NumPy / SciPy** | `3.11.18` / `3.29.0` / `2.4.6 (MKL)` / `1.17.1` | Both | Ch. 01–06 | **PASS** | MKL avoids Windows OpenBLAS crashes |
| **PyTorch / CUDA (RTX 5090 `sm_120`)** | `2.11.0+cu128` / CUDA `12.8` / cuDNN `9.19` | `molmatmodel` | Ch. 01–06 | **PASS** | FP64 matmul & autograd verified on `sm_120` |
| **MACE + `torch-dftd`** | `0.3.17` + `0.5.3` | `molmatmodel` | Ch. 01–06 | **PASS** | Exact GPU/CPU parity ($\|\Delta E\|=0$, $\|\Delta F\|\le 3.9\times 10^{-15}$) |
| **MOPAC** | `23.2.5` (`conda-forge` `win-64`) | `qm_backends` | Ch. 01–05 | **PASS** | Both ASE calculator and standalone `.mop` verified |
| **xTB / `xtb-python`** | `6.7.1` / `22.1` (`conda-forge` `win-64`) | `qm_backends` | Ch. 02–05 | **PASS** | Native Windows binary & Python bindings verified |
| **PySCF + `simple-dftd3` / `dftd4`** | `2.15.1` / `1.4.0` / `4.2.0` (`conda-forge` `win-64`) | `qm_backends` | Ch. 02, 04b | **PASS** | All-electron DFT & D3(BJ) verified natively |
| **NWChem** | Linux/MPI only (no `win-64` binary) | — | Ch. 01, 02 (required) | **BLOCKED** | No official native Windows or `conda-forge win-64` package; WSL2 prohibited. Linux/WSL2 script preserved; `PySCF` is an additional native DFT backend, not a substitute for `NWChem` |
| **Quantum ESPRESSO (`pw.x`)** | Linux/MPI only (no `conda-forge win-64`) | — | Optional (Ex. 01) | **BLOCKED** | Not required by Challenges 02–06; no `conda-forge win-64` build |
| **ALIGNN / DGL** | `alignn 2026.11.2`, `dgl 2.2.1` | — | Optional (Ex. 01) | **BLOCKED** | Not required by Challenges 02–06; syllabus wheel URL `data.dgl.ai` fails DNS resolution and PyPI `dgl 2.2.1` targets older PyTorch ABIs incompatible with `PyTorch 2.11+cu128` (`sm_120`) |

---

## 5. Execution Instructions

Set `$EnvRoot` to your Conda environments directory (or activate `molmatmodel` and `qm_backends` directly):

```powershell
$EnvRoot = "<PATH_TO_CONDA_ENVS>"

# 1. Verify MLIP / Blackwell GPU environment
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
& "$EnvRoot\molmatmodel\python.exe" Challenge_01\scripts\check_mlip_gpu.py

# 2. Verify native Windows QM backends (MOPAC, xTB, PySCF, DFT-D3)
$qm = "$EnvRoot\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
& "$qm\python.exe" Challenge_01\scripts\check_qm_backends.py
```

For Linux/WSL2 reproduction of the blocked NWChem check, see `scripts/check_nwchem_linux_ref.py`.

---

## 6. Numerical Results

Taken verbatim from `outputs/challenge01_mlip_gpu.json` and `outputs/challenge01_qm_backends.json`:

- **Blackwell GPU (`sm_120`, 23.86 GB VRAM) FP64 Parity:** MatMul `|CPU − GPU| = 0.000e+00`; Autograd max diff = `3.638e-12` (**PASS**).
- **ASE Classical Calculators (MKL Check):** `EMT (H2O)`: $E = 2.619811\text{ eV}$; `LJ (Ar2, 3.8 Å)`: $E = -0.010336\text{ eV}$; `Morse (H2, 0.74 Å)`: $E = 13.128737\text{ eV}$ (**PASS**).

| Engine / Model | Test System | Computed Value | Max Force ($\text{eV/\AA}$) | GPU–CPU Parity | Status |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **MACE-OFF23 (medium)** | $\mathrm{H_2O}$ (`float64`, CUDA) | $-2081.116397\text{ eV}$ | $0.647487$ | $\|\Delta E\|=0.00$, $\|\Delta F\|=4.44\times 10^{-16}$ | **PASS** |
| **MACE-MP-0 (med + D3)** | $\mathrm{H_2O}$ (`float64`, CUDA) | $-14.169148\text{ eV}$ | $0.226262$ | $\|\Delta E\|=0.00$, $\|\Delta F\|=3.89\times 10^{-15}$ | **PASS** |
| **MOPAC (ASE PM7)** | $\mathrm{H_2O}$ | $\Delta_f H^\circ = -2.501942\text{ eV}$ ($-241.40\text{ kJ/mol}$) | $0.431155$ | CPU | **PASS** |
| **MOPAC (CLI `.mop`)** | $\mathrm{H_2O}$ | `returncode = 0`, `FINAL HEAT OF FORMATION` parsed | — | CPU | **PASS** |
| **GFN2-xTB (`xtb-python`)** | $\mathrm{H_2O}$ | $-137.967776\text{ eV}$ | $0.749515$ | CPU | **PASS** |
| **PySCF (`B3LYP/6-31G*`)** | $\mathrm{H_2O}$ (RKS) | $-76.40702357\text{ Ha}$ ($-2079.141013\text{ eV}$) | $0.018781$ | CPU | **PASS** |
| **PySCF + `simple-dftd3`** | $\mathrm{H_2O}$ (`B3LYP-D3BJ`) | $-76.40759747\text{ Ha}$ ($\Delta E_\mathrm{disp} = -0.000574\text{ Ha}$) | — | CPU | **PASS** |

---

## 7. Figures and Tables

Quantitative verification tables are provided in Sections 4 and 6; raw machine-readable logs and outputs are archived in `outputs/` and `logs/`.

---

## 8. Validation Against Appropriate References

- `MACE-OFF23` and `MACE-MP-0 + D3` agree between RTX 5090 CUDA and CPU to machine precision ($|\Delta F| \le 3.9 \times 10^{-15}\text{ eV/\AA}$).
- `MOPAC PM7` returns $\Delta_f H^\circ_{298}(\mathrm{H_2O}) = -241.40\text{ kJ/mol}$ on the unrelaxed G2 structure (relaxing to $-241.83\text{ kJ/mol}$ in Challenge 02, matching NIST $-241.83\text{ kJ/mol}$).
- `PySCF B3LYP/6-31G*` matches standard B3LYP/6-31G* water energies to sub-millihartree accuracy (minor VWN3 vs VWN5 convention difference vs NWChem).

---

## 9. Discussion of Uncertainties and Limitations

- **Unresolved Linux-Only / ABI-Incompatible Backends:** `NWChem` (explicitly required by Challenges 01 and 02), optional `Quantum ESPRESSO (pw.x)`, and optional `ALIGNN/DGL` are **BLOCKED** under the strict native-Windows portable constraint (no WSL2 installation, no global system changes). Third-party Cygwin-wrapped distributions (e.g., Winmostar's `CygwinWM` NWChem) are non-standard and excluded from conda-forge. Because `NWChem` is explicitly required by Challenge 01, this challenge is classified as **PARTIALLY COMPLETED — NWChem BLOCKED** (`PySCF` is verified as an additional native backend, not as proof of `NWChem` execution).

---

## 10. Conclusions

All native Windows engines required for Challenges 01–06 (`ASE`, `MACE`, `torch-dftd`, `PyTorch CUDA sm_120`, `MOPAC 23.2.5`, `GFN2-xTB`, and `PySCF 2.15.1 + simple-dftd3`) passed functional and numerical parity verification. Linux-only MPI codes (`NWChem`, `pw.x`) and ABI-incompatible optional `ALIGNN/DGL` are transparently classified as `BLOCKED` with Linux/WSL2 reproduction scripts preserved.

*AI Assistance Disclosure:* An AI assistant assisted with environment verification scripts and documentation formatting; all commands were executed locally on the participant's workstation.

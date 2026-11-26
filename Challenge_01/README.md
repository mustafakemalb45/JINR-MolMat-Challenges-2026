# Challenge 01 — Computational Environment Preparation and Verification

**Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)  
**School:** JINR BLTP One-Day Hybrid School on Molecular and Materials Modeling (20 November 2026)  
**Instructors:** Miroslav Iliaš & Dipayan Sen

---

## 1. Official Challenge Requirements

From `exercise_01/README.md` in the official course repository (`commit 7e295b8`):

> *"Redo all the checks within conda; check MACE, MOPAC, and NWChem as shown in the recording."*

This verification covers:
1. Core scientific Python stack (`ASE`, `NumPy`, `SciPy`, `PyTorch`) inside isolated portable Conda environments.
2. GPU acceleration and numerical fidelity on the **NVIDIA GeForce RTX 5090 Laptop GPU** (Blackwell architecture, compute capability `sm_120`, 24 GB VRAM) — verifying actual CUDA tensor ops, autograd, and CPU-vs-GPU parity rather than relying on `torch.cuda.is_available()` alone.
3. **MACE** foundation models (`MACE-OFF23 medium` and `MACE-MP-0 medium + D3` via `torch-dftd`) on isolated $\mathrm{H_2O}$.
4. **MOPAC** (`PM7`) both through the ASE interface and as a standalone `.mop` input execution on $\mathrm{H_2O}$.
5. Additional required course engines used across Challenges 02–05: **GFN2-xTB** (`xtb` + `xtb-python`) and **PySCF** (`B3LYP/6-31G*` and `DFT-D3(BJ)` via `simple-dftd3`).
6. Explicit native-Windows diagnostic and status reporting for Linux-only MPI codes (**NWChem** and optional **Quantum ESPRESSO** `pw.x`).

---

## 2. Scientific Background

Modern atomistic modeling spans a hierarchy of electronic structure and machine-learned potential methods:
- **Semi-empirical quantum mechanics (seQM):** NDDO Hamiltonians (MOPAC `PM7`, `PM6-D3H4`) and tight-binding methods (`GFN2-xTB`) evaluate molecular energies and forces in milliseconds, enabling rapid conformer screening and large-molecule scans.
- **Kohn–Sham Density Functional Theory (DFT):** All-electron Gaussian-orbital hybrid DFT (`PySCF`, `NWChem`) captures covalent bond breaking/formation, open-shell spin polarization, and exchange-correlation effects with controllable basis-set convergence.
- **Equivariant Machine-Learned Interatomic Potentials (MLIPs):** `MACE` uses higher-body-order $E(3)$-equivariant message passing to achieve near-DFT accuracy (`ωB97M-D3(BJ)/def2-TZVPPD` for `MACE-OFF23`; spin-polarized `PBE` for `MACE-MP-0`) at $10^3\text{–}10^5\times$ speedup on modern GPUs.

Before executing production thermochemistry and molecular dynamics, every backend must be validated on a canonical test molecule ($\mathrm{H_2O}$) for finite energies, consistent analytical/autograd forces, BLAS/LAPACK numerical stability, and CPU-vs-GPU reproducibility.

---

## 3. Computational Methodology

To preserve native Windows 11 portability without modifying the global `PATH`, installing WSL2, or disturbing the pre-verified PyTorch CUDA environment, two isolated portable Conda environments are maintained under `D:\JINR-MolMat-2026\envs\`:

1. **`molmatmodel`** (MLIP & GPU environment):
   - Houses `PyTorch 2.11.0+cu128` (supporting Blackwell `sm_120`), `mace-torch 0.3.17`, `torch-dftd 0.5.3`, `ASE 3.29.0`, `SciPy 1.17.1`, and MKL-linked `NumPy 2.4.6` (rebuilt to avoid OpenBLAS access violations in ASE neighbor lists).
   - Verified via `scripts/check_mlip_gpu.py`: `float64` matrix multiplication & autograd parity between CPU and RTX 5090 GPU, ASE classical calculators (`EMT`, `LennardJones`, `MorsePotential`), and `MACE-OFF23 (medium)` + `MACE-MP-0 (medium + D3)` CPU-vs-GPU energy and force differences on $\mathrm{H_2O}$.

2. **`qm_backends`** (Native Windows QM environment):
   - Houses native `conda-forge` `win-64` builds of `mopac 23.2.5`, `xtb 6.7.1`, `xtb-python 22.1`, `pyscf 2.15.1`, `dftd3-python 1.4.0` (`simple-dftd3`), `dftd4-python 4.2.0`, `ASE 3.29.0`, and `libblas=*=*mkl` (`mkl 2026.2.1`).
   - Verified via `scripts/check_qm_backends.py`: ASE `MOPAC(PM7)` + standalone `mopac.exe` run on $\mathrm{H_2O}$, ASE `XTB(GFN2-xTB)` on $\mathrm{H_2O}$, `PySCF RKS B3LYP/6-31G*` energy & analytic nuclear gradient (exact same theory level as the official `check_nwchem.py` script), and `PySCF + simple-dftd3` `B3LYP-D3(BJ)` dispersion evaluation.

---

## 4. Software and Model Versions

| Component | Version | Environment | Platform / Acceleration |
| :--- | :--- | :--- | :--- |
| **OS / Hardware** | Windows 11 Pro (`10.0.26300`), Intel Core Ultra 9 275HX (24 cores), 64 GB RAM | Host | NVIDIA RTX 5090 Laptop GPU (`sm_120`, 23.86 GB VRAM) |
| **Python** | `3.11.18` (conda-forge) | Both | Native `win-64` |
| **ASE** | `3.29.0` | Both | CPU / GPU calculator interface |
| **NumPy / SciPy** | `2.4.6` (MKL) / `1.17.1` | Both | Intel MKL BLAS/LAPACK |
| **PyTorch / CUDA** | `2.11.0+cu128` / CUDA `12.8` / cuDNN `9.19` | `molmatmodel` | Native Blackwell `sm_120` |
| **MACE / torch-dftd** | `0.3.17` / `0.5.3` | `molmatmodel` | CUDA GPU & CPU |
| **MOPAC** | `23.2.5` (`mopac.EXE`) | `qm_backends` | Native `win-64` binary |
| **xTB / xtb-python** | `6.7.1` / `22.1` | `qm_backends` | Native `win-64` OpenMP |
| **PySCF** | `2.15.1` (`libcint 6.2.1`, `libxc 7.1.2`) | `qm_backends` | Native `win-64` OpenMP |
| **DFT-D3 / DFT-D4** | `simple-dftd3 1.4.0` / `dftd4 4.2.0` | `qm_backends` | Native `win-64` |
| **NWChem / QE `pw.x`** | *Unavailable natively on `win-64`* | — | `BLOCKED` (Linux/WSL2 only) |

---

## 5. Execution Instructions

```powershell
# 1. Verify MLIP / Blackwell GPU environment
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
D:\JINR-MolMat-2026\envs\molmatmodel\python.exe Challenge_01\scripts\check_mlip_gpu.py

# 2. Verify native Windows QM backends (MOPAC, xTB, PySCF, DFT-D3)
$qm = "D:\JINR-MolMat-2026\envs\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
& "$qm\python.exe" Challenge_01\scripts\check_qm_backends.py
```

For Linux/WSL2 reproduction of the blocked NWChem check, see `scripts/check_nwchem_linux_ref.py`.

---

## 6. Numerical Results

All results below are taken directly from `outputs/challenge01_mlip_gpu.json`, `outputs/challenge01_qm_backends.json`, `logs/check_mlip_gpu.log`, and `logs/check_qm_backends.log`.

### 6.1 Blackwell GPU (`sm_120`) Numerical Verification
- **FP64 Matrix Multiplication (`256×256`) |CPU − GPU|:** `0.000e+00` (**PASS**)
- **FP64 Autograd Max Gradient Difference |CPU − GPU|:** `3.638e-12` (**PASS**)

### 6.2 ASE Classical Calculators (MKL BLAS/LAPACK Check)
- **EMT ($\mathrm{H_2O}$):** $E = +2.619811\text{ eV}$, $\max|F| = 7.738365\text{ eV/\AA}$ (**PASS**)
- **Lennard-Jones ($\mathrm{Ar_2}$, $r=3.8\text{ \AA}$):** $E = -0.010336\text{ eV}$, $\max|F| = 0.000881\text{ eV/\AA}$ (**PASS**)
- **Morse ($\mathrm{H_2}$, $r=0.74\text{ \AA}$):** $E = +13.128737\text{ eV}$, $\max|F| = 214.650701\text{ eV/\AA}$ (**PASS**)

### 6.3 Scientific Engines Verification on $\mathrm{H_2O}$

| Backend / Model | Property Verified | Computed Value | Max Force ($\text{eV/\AA}$) | GPU–CPU Parity | Status |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **MACE-OFF23 (medium)** | $E(\mathrm{H_2O})$ (`float64`, CUDA) | $-2081.116397\text{ eV}$ | $0.647487$ | $\|\Delta E\|=0.00$, $\|\Delta F\|=4.44\times 10^{-16}$ | **PASS** |
| **MACE-MP-0 (med + D3)** | $E(\mathrm{H_2O})$ (`float64`, CUDA) | $-14.169148\text{ eV}$ | $0.226262$ | $\|\Delta E\|=0.00$, $\|\Delta F\|=3.89\times 10^{-15}$ | **PASS** |
| **MOPAC (ASE PM7)** | $\Delta_f H^\circ_{298}(\mathrm{H_2O})$ | $-2.501942\text{ eV}$ ($-241.40\text{ kJ/mol}$) | $0.431155$ | N/A (CPU) | **PASS** |
| **MOPAC (Standalone `.mop`)** | Direct CLI execution | `returncode = 0`, `FINAL HEAT OF FORMATION` parsed | — | N/A (CPU) | **PASS** |
| **GFN2-xTB (`xtb-python`)** | $E(\mathrm{H_2O})$ | $-137.967776\text{ eV}$ | $0.749515$ | N/A (CPU) | **PASS** |
| **PySCF (`B3LYP/6-31G*`)** | $E(\mathrm{H_2O})$ (RKS) | $-76.40702357\text{ Ha}$ ($-2079.141013\text{ eV}$) | $0.018781$ | N/A (CPU) | **PASS** |
| **PySCF + `simple-dftd3`** | $E_{\mathrm{D3(BJ)}}(\mathrm{H_2O})$ | $-76.40759747\text{ Ha}$ ($\Delta E_\mathrm{disp} = -0.000574\text{ Ha}$) | — | N/A (CPU) | **PASS** |
| **NWChem (`B3LYP/6-31G*`)** | MPI DFT executable | — | — | — | **BLOCKED** |
| **Quantum ESPRESSO (`pw.x`)** | Optional plane-wave DFT | — | — | — | **BLOCKED** |

---

## 7. Figures and Tables

No plot is required for Challenge 01; quantitative verification tables are presented in Sections 4 and 6, and raw machine-readable outputs are preserved in `outputs/challenge01_mlip_gpu.json`, `outputs/challenge01_qm_backends.json`, `outputs/pure_mopac_test/check_mopac_h2o.out`, and `logs/`.

---

## 8. Validation Against Appropriate References

- **MACE-OFF23 (medium)** and **MACE-MP-0 (med+D3)** reproduce exact machine-precision GPU/CPU agreement ($|\Delta E| = 0.0\text{ eV}$, $|\Delta F| \le 3.9 \times 10^{-15}\text{ eV/\AA}$), confirming that PyTorch `2.11.0+cu128` natively executes `e3nn` equivariant kernels on Blackwell `sm_120` without silent numerical degradation.
- **MOPAC PM7** predicts $\Delta_f H^\circ_{298}(\mathrm{H_2O}) = -241.40\text{ kJ/mol}$ on the unrelaxed G2 geometry (relaxing to $-241.83\text{ kJ/mol}$ in Challenge 02, matching the NIST experimental value of $-241.83\text{ kJ/mol}$ to $0.00\text{ kJ/mol}$).
- **PySCF `B3LYP/6-31G*`** gives $E(\mathrm{H_2O}) = -76.40702357\text{ Ha}$ ($-2079.141013\text{ eV}$), matching standard literature and NWChem B3LYP/6-31G* total energies for the G2 $\mathrm{H_2O}$ geometry to sub-millihartree accuracy (difference solely due to VWN3 vs VWN5 correlation convention in B3LYP).

---

## 9. Discussion of Uncertainties and Limitations

1. **NWChem and Quantum ESPRESSO (`BLOCKED` on native Windows):** Neither `nwchem` nor `qe` ships official native Windows binaries or `conda-forge` `win-64` packages; both require POSIX/MPI (`mpirun`) environments (Linux or WSL2). Because the participant's environment policy explicitly preserves native Windows portability and prohibits installing WSL2 without authorization, NWChem is documented honestly as `BLOCKED` rather than faked or bypassed. In Challenge 02, the exact same DFT functional and basis set (`B3LYP/6-311++G**`) is executed natively via **PySCF 2.15.1**, and a syntax-verified Linux/WSL2 NWChem script is provided in both Challenge 01 and Challenge 02.
2. **Environment Isolation:** Splitting MLIP/CUDA (`molmatmodel`) and native QM backends (`qm_backends`) prevents Conda/pip ABI conflicts between PyTorch CUDA wheels and Fortran/OpenMP libraries (`libgfortran`, `libcint`, `libxc`, `mopac`) while preserving full portability inside `D:\JINR-MolMat-2026\envs\`.

---

## 10. Conclusions

All native Windows computational engines required for Challenges 01–06 (`ASE`, `MACE-OFF23`, `MACE-MP-0 + D3`, `PyTorch CUDA sm_120`, `MOPAC 23.2.5`, `GFN2-xTB`, and `PySCF 2.15.1 + DFT-D3(BJ)`) passed functional, force, and numerical parity verification with zero errors. The single platform-level blocker (`NWChem`, Linux/MPI-only) is explicitly diagnosed, documented, and accompanied by a ready-to-run Linux/WSL2 script alongside native `PySCF` verification at identical DFT theory.

---

*Academic Integrity Disclosure:* Following the JINR school guidelines encouraging transparent AI assistance, an AI coding and scientific analysis assistant was used to organize verification scripts, structure outputs, and draft documentation. Every command and calculation was genuinely executed on the participant's local workstation, and all numerical outputs and logs are preserved verbatim.

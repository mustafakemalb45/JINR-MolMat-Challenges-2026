# Reproducibility Guide — JINR-MolMat-Challenges-2026

This document specifies hardware, portable Conda/pip environment specifications, CUDA PyTorch wheel sources, model checkpoints, deterministic seeds, and exact commands required to reproduce all calculations, tables, and figures in `JINR-MolMat-Challenges-2026`.

---

## 1. Reference Workstation

- **System:** Alienware 16 Area-51 | Intel Core Ultra 9 275HX (24 cores) | 64 GB RAM
- **GPU:** NVIDIA GeForce RTX 5090 Laptop GPU (Blackwell, `sm_120`, 24 GB VRAM)
- **OS:** Windows 11 Pro (`10.0.26300`)
- **Official Course Repository Verified:** `https://github.com/Schools-on-Molecular-Materials-Modeling/Molecular-and-Materials-Modeling-2026-November` (`commit 7e295b80ffc7ee097865093b302a4637fbea3387`)

---

## 2. Portable Isolated Environments

All Python scripts use `Path(__file__).resolve().parent.parent` for relative I/O and contain no hardcoded absolute paths. Both `environment.yml` and `environment_qm_backends.yml` use portable environment names (`molmatmodel` and `qm_backends`) with all local `prefix:` entries removed.

### Environment A: `molmatmodel` (MLIPs & CUDA GPU)
- **Files:** [environment.yml](environment.yml), [requirements.txt](requirements.txt)
- **Exact Creation & CUDA 12.8 PyTorch Installation Procedure:**
  Because `torch==2.11.0+cu128`, `torchvision==0.26.0+cu128`, and `torchaudio==2.11.0+cu128` are hosted on the official PyTorch CUDA 12.8 wheel index rather than default PyPI, recreate the environment in two clean steps:
  ```powershell
  # Step 1: Create base Conda environment with MKL-backed NumPy/SciPy and ASE
  conda create -y -n molmatmodel -c conda-forge --override-channels `
      python=3.11 "libblas=*=*mkl" numpy=2.4.6 scipy=1.17.1 ase=3.29.0 matplotlib-base=3.11.2

  # Step 2: Install PyTorch CUDA 12.8 wheels (for Blackwell sm_120 / CUDA 12.8) and MACE stack
  conda activate molmatmodel
  pip install --index-url https://download.pytorch.org/whl/cu128 `
      torch==2.11.0 torchvision==0.26.0 torchaudio==2.11.0
  pip install mace-torch==0.3.17 torch-dftd==0.5.3 pymatgen==2026.10.24 pandas==3.1.1
  ```
  *(Alternatively, `pip install -r requirements.txt` uses the `--extra-index-url https://download.pytorch.org/whl/cu128` header included at the top of `requirements.txt`.)*
- **Required PyTorch 2.6+ compatibility flag for MACE/e3nn checkpoints:**
  ```powershell
  $env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
  ```

### Environment B: `qm_backends` (Native Windows seQM & All-Electron DFT)
- **File:** [environment_qm_backends.yml](environment_qm_backends.yml)
- **Portable Creation Command (`conda-forge` `win-64`):**
  ```powershell
  conda env create -f environment_qm_backends.yml
  # Or equivalently from minimal explicit specs:
  conda create -y -n qm_backends -c conda-forge --override-channels `
      python=3.11 "libblas=*=*mkl" numpy scipy ase mopac xtb xtb-python `
      pyscf dftd3-python dftd4-python matplotlib pandas
  ```
- **Verified Packages:** Python `3.11.18`, `mopac 23.2.5`, `xtb 6.7.1`, `xtb-python 22.1`, `pyscf 2.15.1` (`libcint 6.2.1`, `libxc 7.1.2`), `dftd3-python 1.4.0` (`simple-dftd3`), `dftd4-python 4.2.0`, `ASE 3.29.0`, `mkl 2026.2.1`.

---

## 3. Excluded Large Files & Checkpoint Acquisition

Binary model weights (`*.model`, `*.pt`), Conda package caches, and temporary directories are excluded via `.gitignore`. MACE checkpoints auto-download on first run via `mace-torch`:

| Checkpoint | Used In | Size | Source |
| :--- | :--- | :---: | :--- |
| `MACE-OFF23_small.model` | Challenge 06 | 7.0 MB | `ACEsuit/mace-off` (`mace_off(model="small")`) |
| `MACE-OFF23_medium.model` | Challenges 01, 03, 04a, 05 | 17.5 MB | `ACEsuit/mace-off` (`mace_off(model="medium")`) |
| `2023-12-03-mace-128-L1_epoch-199.model` (`MACE-MP-0 medium`) | Challenges 01, 02, 05 | 42.4 MB | `ACEsuit/mace-mp` (`mace_mp(model="medium")`) |

---

## 4. End-to-End Reproduction Commands (Portable PowerShell)

Replace `$EnvRoot` with the parent directory containing your `molmatmodel` and `qm_backends` Conda environments (or activate each named Conda environment directly):

```powershell
$EnvRoot = "<PATH_TO_CONDA_ENVS>"
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
$pyMACE = "$EnvRoot\molmatmodel\python.exe"
$qm     = "$EnvRoot\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
$pyQM   = "$qm\python.exe"

# Challenge 01
& $pyMACE Challenge_01\scripts\check_mlip_gpu.py
& $pyQM   Challenge_01\scripts\check_qm_backends.py

# Challenge 02
& $pyMACE Challenge_02\scripts\ethane_combustion_mace.py
& $pyQM   Challenge_02\scripts\ethane_combustion_mopac.py
& $pyQM   Challenge_02\scripts\ethane_combustion_xtb.py
& $pyQM   Challenge_02\scripts\ethane_combustion_pyscf.py
& $pyMACE Challenge_02\scripts\plot_challenge02.py

# Challenge 03
& $pyMACE Challenge_03\scripts\propene_hydrogenation_mace.py
& $pyQM   Challenge_03\scripts\propene_hydrogenation_mopac.py
& $pyQM   Challenge_03\scripts\propene_hydrogenation_xtb.py
& $pyMACE Challenge_03\scripts\plot_challenge03.py

# Challenge 04
& $pyMACE Challenge_04\scripts\diels_alder_acrylonitrile_mace.py
& $pyQM   Challenge_04\scripts\diels_alder_acrylonitrile_mopac.py
& $pyQM   Challenge_04\scripts\diels_alder_acrylonitrile_xtb.py
& $pyQM   Challenge_04\scripts\diels_alder_cyclohexene_pyscf.py
& $pyQM   Challenge_04\scripts\diels_alder_cyclohexene_pyscf_audit.py
& $pyMACE Challenge_04\scripts\plot_challenge04.py

# Independent Eckart-Projected Hessian Revalidation & xTB CLI Thermochemistry Sync
& $pyMACE revalidate_hessians_eckart.py --backend mace
& $pyQM   revalidate_hessians_eckart.py --backend qm
& $pyMACE revalidate_hessians_eckart.py --backend merge
& $pyMACE recalculate_xtb_thermo_from_eckart.py

# Challenge 05
& $pyMACE Challenge_05\scripts\coronene_dimer_mace.py
& $pyQM   Challenge_05\scripts\coronene_dimer_mopac.py
& $pyQM   Challenge_05\scripts\coronene_dimer_xtb.py
& $pyMACE Challenge_05\scripts\plot_challenge05.py

# Challenge 06 (Official 3x4000 + 1x8000 runs, plus optional supplemental audit run)
& $pyMACE Challenge_06\scripts\run_water_md_challenge.py --mode all
& $pyMACE Challenge_06\scripts\run_water_md_audit_supplemental.py
& $pyMACE Challenge_06\scripts\plot_challenge06.py
```

*Note on CUDA MD reproducibility:* Because GPU `float32` atomic reductions in PyTorch/MACE are non-associative across thread blocks, exact bit-for-bit trajectory identity is not guaranteed across independent CUDA runs even with identical NumPy RNG seeds (verified in Challenge 06: `run1` vs `run4` with `seed=42` diverged by `0.0598 Å` RMSD after 1,000 equilibration steps); ensemble structural observables remain consistent within sampling variance.

---

## 5. Linux / WSL2 Execution for Blocked Backends

`NWChem` (explicitly required by Challenges 01 and 02, `BLOCKED` on native Windows without WSL2) and optional `Quantum ESPRESSO (pw.x)` require a Linux/MPI environment:
```bash
conda create -n molmat_linux -c conda-forge python=3.11 ase nwchem openmpi
conda activate molmat_linux
python Challenge_01/scripts/check_nwchem_linux_ref.py
python Challenge_02/scripts/ethane_combustion_nwchem_linux_ref.py
```

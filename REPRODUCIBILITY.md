# Reproducibility Guide — JINR-MolMat-Challenges-2026

This document specifies exact hardware, software environments, model checkpoints, random seeds, and step-by-step commands required to reproduce every calculation, table, and figure in `JINR-MolMat-Challenges-2026`.

---

## 1. Reference Workstation Specification

- **Machine:** Alienware 16 Area-51
- **CPU:** Intel Core Ultra 9 275HX (24 cores)
- **Memory:** 64 GB RAM
- **GPU:** NVIDIA GeForce RTX 5090 Laptop GPU (Blackwell architecture, compute capability `sm_120`, 24 GB VRAM)
- **Operating System:** Windows 11 Pro (`10.0.26300`)
- **Official Course Repository Synced:** `https://github.com/Schools-on-Molecular-Materials-Modeling/Molecular-and-Materials-Modeling-2026-November` (`commit 7e295b8`)

---

## 2. Portable Isolated Conda Environments

To preserve native Windows 11 portability with zero modifications to global `PATH` or Windows registry, and to prevent ABI conflicts between CUDA PyTorch wheels and Fortran/OpenMP quantum-chemistry libraries, two portable Conda environments are used under `D:\JINR-MolMat-2026\envs\`:

### Environment A: `molmatmodel` (MLIPs & CUDA GPU)
- **Spec files:** `environment.yml`, `requirements.txt`
- **Key packages:** Python `3.11.18`, `PyTorch 2.11.0+cu128`, `mace-torch 0.3.17`, `torch-dftd 0.5.3`, `pymatgen 2026.10.24`, `ASE 3.29.0`, `SciPy 1.17.1`, `NumPy 2.4.6` (linked against Intel MKL to avoid Windows OpenBLAS neighbor-list access violations), `matplotlib 3.11.2`, `pandas 3.1.1`.
- **Required environment variable (PyTorch 2.6+ pickle compatibility with MACE/e3nn checkpoints):**
  ```powershell
  $env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
  ```

### Environment B: `qm_backends` (Native Windows seQM & All-Electron DFT)
- **Spec file:** `environment_qm_backends.yml`
- **Creation command (reproducible on any Windows x86_64 machine with Miniforge):**
  ```powershell
  conda create -y -p .\envs\qm_backends -c conda-forge --override-channels `
      python=3.11 "libblas=*=*mkl" numpy scipy ase mopac xtb xtb-python `
      pyscf dftd3-python dftd4-python matplotlib pandas
  ```
- **Key packages:** Python `3.11.18`, `mopac 23.2.5`, `xtb 6.7.1`, `xtb-python 22.1`, `pyscf 2.15.1`, `dftd3-python 1.4.0` (`simple-dftd3`), `dftd4-python 4.2.0`, `ASE 3.29.0`, `mkl 2026.2.1`.

---

## 3. Excluded Large Files & Automatic Checkpoint Acquisition

Per repository hygiene standards, binary model checkpoints (`*.model`, `*.pt`), Conda package caches, and temporary DFT/vibration scratch directories are excluded via `.gitignore`. All MACE foundation checkpoints are automatically downloaded and cached on first execution by `mace-torch`:

| Checkpoint | Used In | Approximate Size | Automatic Source |
| :--- | :--- | :---: | :--- |
| `MACE-OFF23_small.model` | Challenge 06 | 7.0 MB | `ACEsuit/mace-off` via `mace_off(model="small")` |
| `MACE-OFF23_medium.model` | Challenges 01, 03, 04a, 05 | 17.5 MB | `ACEsuit/mace-off` via `mace_off(model="medium")` |
| `2023-12-03-mace-128-L1_epoch-199.model` (`MACE-MP-0 medium`) | Challenges 01, 02, 05 | 42.4 MB | `ACEsuit/mace-mp` via `mace_mp(model="medium")` |

---

## 4. Exact End-to-End Reproduction Commands

```powershell
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
$pyMACE = "D:\JINR-MolMat-2026\envs\molmatmodel\python.exe"
$qm = "D:\JINR-MolMat-2026\envs\qm_backends"
$env:PATH = "$qm\Library\bin;$qm\Scripts;$qm;$env:PATH"
$pyQM = "$qm\python.exe"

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
& $pyMACE Challenge_04\scripts\plot_challenge04.py

# Challenge 05
& $pyMACE Challenge_05\scripts\coronene_dimer_mace.py
& $pyQM   Challenge_05\scripts\coronene_dimer_mopac.py
& $pyQM   Challenge_05\scripts\coronene_dimer_xtb.py
& $pyMACE Challenge_05\scripts\plot_challenge05.py

# Challenge 06 (Deterministic RNG seeds: 42, 137, 2026 for 4000-step runs; 42 for 8000-step run)
& $pyMACE Challenge_06\scripts\run_water_md_challenge.py --mode all
& $pyMACE Challenge_06\scripts\plot_challenge06.py
```

---

## 5. Reproducibility of Linux-Only Blocked Scripts (NWChem)

On Linux or WSL2 (Ubuntu), the blocked NWChem scripts in Challenges 01 and 02 can be executed directly via:
```bash
conda create -n molmat_linux -c conda-forge python=3.11 ase nwchem openmpi
conda activate molmat_linux
python Challenge_01/scripts/check_nwchem_linux_ref.py
python Challenge_02/scripts/ethane_combustion_nwchem_linux_ref.py
```

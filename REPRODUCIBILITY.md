# Reproducibility Guide — JINR-MolMat-Challenges-2026

This document specifies hardware, isolated portable Conda environments, model checkpoints, deterministic seeds, and exact execution commands required to reproduce all calculations, tables, and figures in `JINR-MolMat-Challenges-2026`.

---

## 1. Reference Workstation

- **System:** Alienware 16 Area-51 | Intel Core Ultra 9 275HX (24 cores) | 64 GB RAM
- **GPU:** NVIDIA GeForce RTX 5090 Laptop GPU (Blackwell, `sm_120`, 24 GB VRAM)
- **OS:** Windows 11 Pro (`10.0.26300`)
- **Official Course Repository Verified:** `https://github.com/Schools-on-Molecular-Materials-Modeling/Molecular-and-Materials-Modeling-2026-November` (`commit 7e295b80ffc7ee097865093b302a4637fbea3387`)

---

## 2. Portable Isolated Conda Environments

All scripts use `Path(__file__).resolve().parent.parent` for relative I/O and contain no hardcoded absolute paths. On the reference workstation, two portable Conda environments reside under `$EnvRoot = "D:\JINR-MolMat-2026"` (adapt `$EnvRoot` to any target directory):

### Environment A: `molmatmodel` (MLIPs & CUDA GPU)
- **Specs:** `environment.yml`, `requirements.txt`
- **Packages:** Python `3.11.18`, `PyTorch 2.11.0+cu128`, `mace-torch 0.3.17`, `torch-dftd 0.5.3`, `pymatgen 2026.10.24`, `ASE 3.29.0`, `SciPy 1.17.1`, MKL-linked `NumPy 2.4.6`, `matplotlib 3.11.2`, `pandas 3.1.1`.
- **Required PyTorch 2.6+ compatibility flag for MACE/e3nn checkpoints:**
  ```powershell
  $env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
  ```

### Environment B: `qm_backends` (Native Windows seQM & All-Electron DFT)
- **Spec:** `environment_qm_backends.yml`
- **Creation command (native `win-64` Conda-Forge):**
  ```powershell
  conda create -y -p "$EnvRoot\envs\qm_backends" -c conda-forge --override-channels `
      python=3.11 "libblas=*=*mkl" numpy scipy ase mopac xtb xtb-python `
      pyscf dftd3-python dftd4-python matplotlib pandas
  ```
- **Packages:** Python `3.11.18`, `mopac 23.2.5`, `xtb 6.7.1`, `xtb-python 22.1`, `pyscf 2.15.1` (`libcint 6.2.1`, `libxc 7.1.2`), `dftd3-python 1.4.0` (`simple-dftd3`), `dftd4-python 4.2.0`, `ASE 3.29.0`, `mkl 2026.2.1`.

---

## 3. Excluded Large Files & Checkpoint Acquisition

Binary model weights (`*.model`, `*.pt`), Conda package caches, and scratch directories are excluded via `.gitignore`. MACE checkpoints auto-download on first run via `mace-torch`:

| Checkpoint | Used In | Size | Source |
| :--- | :--- | :---: | :--- |
| `MACE-OFF23_small.model` | Challenge 06 | 7.0 MB | `ACEsuit/mace-off` (`mace_off(model="small")`) |
| `MACE-OFF23_medium.model` | Challenges 01, 03, 04a, 05 | 17.5 MB | `ACEsuit/mace-off` (`mace_off(model="medium")`) |
| `2023-12-03-mace-128-L1_epoch-199.model` (`MACE-MP-0 medium`) | Challenges 01, 02, 05 | 42.4 MB | `ACEsuit/mace-mp` (`mace_mp(model="medium")`) |

---

## 4. End-to-End Reproduction Commands (Portable PowerShell)

```powershell
$EnvRoot = "D:\JINR-MolMat-2026"   # Update if installed elsewhere
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
$pyMACE = "$EnvRoot\envs\molmatmodel\python.exe"
$qm     = "$EnvRoot\envs\qm_backends"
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

*Note on CUDA MD reproducibility:* Because GPU `float32` atomic reductions in PyTorch/MACE are non-associative across thread blocks, exact bit-for-bit trajectory identity is not guaranteed across independent CUDA runs even with identical NumPy RNG seeds (verified in the Challenge 06 audit: `run1` vs `run4` with `seed=42` diverged by `0.042 Å` after 1,000 equilibration steps); ensemble statistical observables remain reproducible within sampling error.

---

## 5. Linux / WSL2 Execution for Blocked Backends

`NWChem` (and optional `Quantum ESPRESSO pw.x`) require a Linux/MPI environment:
```bash
conda create -n molmat_linux -c conda-forge python=3.11 ase nwchem openmpi
conda activate molmat_linux
python Challenge_01/scripts/check_nwchem_linux_ref.py
python Challenge_02/scripts/ethane_combustion_nwchem_linux_ref.py
```

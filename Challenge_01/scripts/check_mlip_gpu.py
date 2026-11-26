#!/usr/bin/env python3
"""
Challenge 01 — Computational Environment Verification (MLIP / GPU Suite)
========================================================================
Runs inside the portable `molmatmodel` conda environment (PyTorch CUDA + MACE + ASE).
Verifies:
  1. Core Python, NumPy (MKL), SciPy, ASE, PyTorch, torch-dftd, MACE versions
  2. NVIDIA RTX 5090 Laptop GPU (Blackwell sm_120) CUDA tensor, autograd, and float64 parity
  3. ASE classical calculators (EMT, Lennard-Jones, Morse)
  4. MACE-OFF23 (medium) and MACE-MP-0 (medium + D3 dispersion) on H2O (CPU vs GPU parity)
  5. External binaries visible in PATH
Saves structured verification report to ../outputs/challenge01_mlip_gpu.json.
"""

import json
import os
import platform
import shutil
import sys
import time
from pathlib import Path

os.environ.setdefault("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD", "1")

import numpy as np
import scipy
import ase
import torch
import mace
import torch_dftd
from ase import Atoms
from ase.build import molecule
from ase.calculators.emt import EMT
from ase.calculators.lj import LennardJones
from ase.calculators.morse import MorsePotential
from mace.calculators import mace_off, mace_mp

BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = BASE_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def main():
    t0 = time.perf_counter()
    report = {
        "environment": "molmatmodel",
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "platform": platform.platform(),
        "python": sys.version,
        "executable": sys.executable,
        "versions": {
            "ase": ase.__version__,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "torch": torch.__version__,
            "cuda_runtime": torch.version.cuda,
            "cudnn": torch.backends.cudnn.version() if torch.cuda.is_available() else None,
            "mace": mace.__version__,
            "torch_dftd": getattr(torch_dftd, "__version__", "installed"),
        },
        "gpu": {},
        "ase_classical": {},
        "mace_checks": {},
        "external_binaries_in_path": {},
    }

    print("=" * 72)
    print("  Challenge 01: Core Python, GPU (Blackwell sm_120) & MACE Verification")
    print("=" * 72)
    for k, v in report["versions"].items():
        print(f"  {k:<16}: {v}")

    # 1. GPU Blackwell sm_120 functional verification
    cuda_ok = torch.cuda.is_available()
    report["gpu"]["cuda_available"] = cuda_ok
    if cuda_ok:
        props = torch.cuda.get_device_properties(0)
        cap = torch.cuda.get_device_capability(0)
        report["gpu"].update({
            "device_name": props.name,
            "compute_capability": f"{cap[0]}.{cap[1]} (sm_{cap[0]}{cap[1]})",
            "total_vram_gb": round(props.total_memory / (1024 ** 3), 2),
        })
        print(f"\n[GPU] {props.name} | sm_{cap[0]}{cap[1]} | {report['gpu']['total_vram_gb']} GB VRAM")

        # Matrix multiplication + autograd + CPU vs GPU consistency (float64)
        torch.manual_seed(42)
        a_cpu = torch.randn(256, 256, dtype=torch.float64, requires_grad=True)
        b_cpu = torch.randn(256, 256, dtype=torch.float64, requires_grad=True)
        c_cpu = (a_cpu @ b_cpu).pow(2).sum()
        c_cpu.backward()

        a_gpu = a_cpu.detach().cuda().requires_grad_(True)
        b_gpu = b_cpu.detach().cuda().requires_grad_(True)
        c_gpu = (a_gpu @ b_gpu).pow(2).sum()
        c_gpu.backward()
        torch.cuda.synchronize()

        val_diff = float(abs(c_cpu.item() - c_gpu.item()))
        grad_diff = float((a_cpu.grad - a_gpu.grad.cpu()).abs().max().item())
        report["gpu"]["fp64_matmul_diff"] = val_diff
        report["gpu"]["fp64_autograd_max_diff"] = grad_diff
        report["gpu"]["status"] = "PASS" if (val_diff < 1e-9 and grad_diff < 1e-9) else "FAIL"
        print(f"[GPU] FP64 MatMul diff = {val_diff:.3e} | Autograd max diff = {grad_diff:.3e} -> {report['gpu']['status']}")
    else:
        report["gpu"]["status"] = "NO_CUDA"

    # 2. ASE Classical Calculators (checks MKL BLAS/LAPACK integrity)
    print("\n=== ASE Classical Calculators ===")
    for name, atoms, calc in [
        ("EMT_H2O", molecule("H2O"), EMT()),
        ("LJ_Ar2", Atoms("Ar2", positions=[[0, 0, 0], [0, 0, 3.8]]), LennardJones(sigma=3.4, epsilon=0.0104)),
        ("Morse_H2", Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]]), MorsePotential()),
    ]:
        atoms.calc = calc
        e = float(atoms.get_potential_energy())
        f = atoms.get_forces()
        fmax = float(np.abs(f).max())
        ok = bool(np.isfinite(e) and np.isfinite(f).all())
        report["ase_classical"][name] = {"energy_eV": e, "max_force_eV_A": fmax, "status": "PASS" if ok else "FAIL"}
        print(f"  [{name:<10}] {'PASS' if ok else 'FAIL'} | E = {e:12.6f} eV | max|F| = {fmax:.6f} eV/A")

    # 3. MACE Smoke Tests + CPU vs GPU Parity (official exercise_01/check-mace-ase)
    print("\n=== MACE Smoke Tests (CPU vs CUDA GPU Parity) ===")
    device = "cuda" if cuda_ok else "cpu"
    for label, kind, model_size, disp in [
        ("MACE-OFF23 (medium)", "off", "medium", False),
        ("MACE-MP-0 (med+D3)", "mp", "medium", True),
    ]:
        def build_calc(dev):
            if kind == "off":
                return mace_off(model=model_size, device=dev, default_dtype="float64")
            return mace_mp(model=model_size, dispersion=disp, device=dev, default_dtype="float64")

        atoms_gpu = molecule("H2O")
        atoms_gpu.center(vacuum=10.0)
        atoms_gpu.calc = build_calc(device)
        e_gpu = float(atoms_gpu.get_potential_energy())
        f_gpu = atoms_gpu.get_forces()

        atoms_cpu = molecule("H2O")
        atoms_cpu.center(vacuum=10.0)
        atoms_cpu.calc = build_calc("cpu")
        e_cpu = float(atoms_cpu.get_potential_energy())
        f_cpu = atoms_cpu.get_forces()

        de = abs(e_gpu - e_cpu)
        df = float(np.abs(f_gpu - f_cpu).max())
        ok = bool(np.isfinite(e_gpu) and de < 1e-8 and df < 1e-8)
        report["mace_checks"][label] = {
            "device": device,
            "energy_gpu_eV": e_gpu,
            "energy_cpu_eV": e_cpu,
            "energy_diff_eV": de,
            "max_force_gpu_eV_A": float(np.abs(f_gpu).max()),
            "force_diff_eV_A": df,
            "status": "PASS" if ok else "FAIL",
        }
        print(
            f"  [{label:<19}] {'PASS' if ok else 'FAIL'} | E_gpu = {e_gpu:12.6f} eV | "
            f"max|F| = {np.abs(f_gpu).max():.6f} eV/A | |dE(GPU-CPU)| = {de:.2e} eV | |dF| = {df:.2e} eV/A"
        )

    # 4. External executables check (as in official exercise_01/check_env.py)
    print("\n=== External Executables in Current PATH ===")
    for binary in ["mopac", "xtb", "nwchem", "pw.x", "mpirun", "gap_fit", "quip"]:
        p = shutil.which(binary)
        report["external_binaries_in_path"][binary] = p
        print(f"  {binary:<10}: {'[OK] ' + p if p else '[NOT IN THIS ENV]'}")

    report["elapsed_s"] = round(time.perf_counter() - t0, 2)
    out_file = OUT_DIR / "challenge01_mlip_gpu.json"
    out_file.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\nSaved JSON report to: {out_file} ({report['elapsed_s']} s)")


if __name__ == "__main__":
    main()

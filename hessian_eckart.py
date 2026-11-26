#!/usr/bin/env python3
"""
Eckart Translational/Rotational Mass-Weighted Hessian Projection Module
=======================================================================
Computes both:
  1. Complete signed 3N unprojected frequency spectrum (cm^-1, imaginary as negative).
  2. Analytical Eckart translational + rotational subspace projection (5 modes for linear,
     6 modes for nonlinear molecules), cleanly separating rigid-body numerical artifacts
     from genuine internal vibrational modes without array-index slicing.
"""

import numpy as np
from ase import units


def eigenvalues_to_signed_cm1(evals):
    """Convert mass-weighted Hessian eigenvalues [eV / (A^2 * amu)] to signed cm^-1."""
    # 1 eV / (A^2 * amu) -> s^-2
    factor_s2 = units._e / (units._amu * 1e-20)
    c_cm_s = units._c * 100.0
    signed = np.sign(evals) * np.sqrt(np.abs(evals) * factor_s2) / (2.0 * np.pi * c_cm_s)
    return signed


def build_eckart_basis(atoms, tol_inertia=1e-6):
    """
    Construct orthonormal basis Q_tr (3N x n_tr) for rigid-body translations and rotations
    in mass-weighted Cartesian coordinates, and its orthogonal complement Q_vib (3N x n_vib).
    """
    masses = atoms.get_masses()
    n_atoms = len(atoms)
    sqrt_m = np.sqrt(masses)
    pos = atoms.get_positions()
    com = np.sum(masses[:, None] * pos, axis=0) / np.sum(masses)
    rel = pos - com

    # 3 translational basis vectors
    vecs = []
    for alpha in range(3):
        v = np.zeros((n_atoms, 3), dtype=float)
        v[:, alpha] = sqrt_m
        vecs.append(v.reshape(-1))

    # Principal moments and axes of inertia
    I_mat = np.zeros((3, 3), dtype=float)
    for i in range(n_atoms):
        r = rel[i]
        I_mat += masses[i] * (np.dot(r, r) * np.eye(3) - np.outer(r, r))
    I_vals, I_axes = np.linalg.eigh(I_mat)

    is_linear = bool(I_vals[0] < tol_inertia and I_vals[1] >= tol_inertia)
    n_rot = 0
    for p in range(3):
        if I_vals[p] < tol_inertia:
            continue
        axis = I_axes[:, p]
        v = np.zeros((n_atoms, 3), dtype=float)
        for i in range(n_atoms):
            v[i] = sqrt_m[i] * np.cross(axis, rel[i])
        vecs.append(v.reshape(-1))
        n_rot += 1

    # Orthonormalize Q_tr via SVD
    M = np.column_stack(vecs)  # (3N, n_tr)
    U, S, _ = np.linalg.svd(M, full_matrices=True)
    n_tr = int(np.sum(S > 1e-10))
    Q_tr = U[:, :n_tr]
    Q_vib = U[:, n_tr:]
    return Q_tr, Q_vib, is_linear, n_tr


def analyze_hessian_eckart(atoms, H_cart, imag_threshold_cm1=-10.0):
    """
    Analyze Cartesian Hessian H_cart [3N x 3N, eV/A^2] using exact Eckart projection.
    Returns full unprojected spectrum, rigid-body subspace spectrum, and internal vibrational spectrum.
    """
    H_sym = 0.5 * (H_cart + H_cart.T)
    masses = atoms.get_masses()
    inv_sqrt_m = np.repeat(1.0 / np.sqrt(masses), 3)
    F = H_sym * np.outer(inv_sqrt_m, inv_sqrt_m)  # mass-weighted Hessian

    # 1. Full unprojected 3N spectrum
    evals_raw = np.linalg.eigvalsh(F)
    freqs_raw_cm1 = eigenvalues_to_signed_cm1(evals_raw)

    # 2. Eckart projection into rigid-body (Q_tr) and internal vibrational (Q_vib) subspaces
    Q_tr, Q_vib, is_linear, n_tr = build_eckart_basis(atoms)
    F_tr = Q_tr.T @ F @ Q_tr
    F_tr = 0.5 * (F_tr + F_tr.T)
    freqs_tr_cm1 = eigenvalues_to_signed_cm1(np.linalg.eigvalsh(F_tr))

    F_vib = Q_vib.T @ F @ Q_vib
    F_vib = 0.5 * (F_vib + F_vib.T)
    freqs_vib_cm1 = eigenvalues_to_signed_cm1(np.linalg.eigvalsh(F_vib))

    # Genuine imaginary internal modes vs tiny numerical noise
    imag_all = [float(f) for f in freqs_vib_cm1 if f < 0.0]
    imag_genuine = [float(f) for f in freqs_vib_cm1 if f < imag_threshold_cm1]
    imag_small_noise = [float(f) for f in freqs_vib_cm1 if imag_threshold_cm1 <= f < 0.0]

    # ZPE from positive internal projected frequencies
    pos_cm1 = [float(f) for f in freqs_vib_cm1 if f > 0.0]
    cm1_to_eV = units._hplanck * units._c * 100.0 / units._e
    zpe_eV = 0.5 * sum(pos_cm1) * cm1_to_eV

    return {
        "n_atoms": len(atoms),
        "is_linear": is_linear,
        "n_tr_projected": n_tr,
        "n_internal_modes": len(freqs_vib_cm1),
        "raw_3N_frequencies_cm1": [round(float(x), 2) for x in freqs_raw_cm1],
        "rigid_body_frequencies_cm1": [round(float(x), 2) for x in freqs_tr_cm1],
        "internal_projected_frequencies_cm1": [round(float(x), 2) for x in freqs_vib_cm1],
        "lowest_internal_cm1": round(float(freqs_vib_cm1[0]), 2),
        "n_imag_internal_all": len(imag_all),
        "n_imag_internal_genuine": len(imag_genuine),
        "imag_internal_all_cm1": [round(x, 2) for x in imag_all],
        "imag_internal_genuine_cm1": [round(x, 2) for x in imag_genuine],
        "imag_internal_noise_cm1": [round(x, 2) for x in imag_small_noise],
        "zpe_projected_eV": round(float(zpe_eV), 6),
    }


def finite_diff_cartesian_hessian(atoms, calc, delta=0.01):
    """Central finite-difference Cartesian Hessian [3N x 3N, eV/A^2] from forces."""
    n_atoms = len(atoms)
    n_dof = 3 * n_atoms
    H = np.zeros((n_dof, n_dof), dtype=float)
    pos0 = atoms.get_positions().copy()

    for i in range(n_atoms):
        for alpha in range(3):
            col = 3 * i + alpha
            a_plus = atoms.copy()
            p_plus = pos0.copy()
            p_plus[i, alpha] += delta
            a_plus.set_positions(p_plus)
            a_plus.calc = calc
            f_plus = a_plus.get_forces().reshape(-1)

            a_minus = atoms.copy()
            p_minus = pos0.copy()
            p_minus[i, alpha] -= delta
            a_minus.set_positions(p_minus)
            a_minus.calc = calc
            f_minus = a_minus.get_forces().reshape(-1)

            # H_jk = d^2E / (dx_j dx_k) = -dF_j / dx_k
            H[:, col] = -(f_plus - f_minus) / (2.0 * delta)
    return 0.5 * (H + H.T)


def xtb_cli_cartesian_hessian(atoms, uhf=0, gfn=2):
    """
    Compute the Cartesian Hessian [3N x 3N, eV/A^2] using the standalone xtb CLI
    (--gfn <gfn> --hess), avoiding the xtb-python 22.1 coordinate-plane gradient
    asymmetry bug for symmetric molecules on x=0 or y=0 planes.
    """
    import subprocess
    import tempfile
    from pathlib import Path
    from ase.io import write as ase_write

    n_dof = 3 * len(atoms)
    with tempfile.TemporaryDirectory() as td:
        xyz_path = Path(td) / "mol.xyz"
        ase_write(xyz_path, atoms)
        cmd = ["xtb", str(xyz_path), "--gfn", str(gfn), "--hess"]
        if uhf:
            cmd += ["--uhf", str(int(uhf))]
        proc = subprocess.run(cmd, cwd=td, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"xtb CLI --hess failed (rc={proc.returncode}): {proc.stderr}")
        hess_path = Path(td) / "hessian"
        vals = []
        for line in hess_path.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if not s or s.startswith("$"):
                continue
            vals.extend(float(x) for x in s.split())
        H = np.array(vals[: n_dof * n_dof], dtype=float).reshape((n_dof, n_dof))
    H_ev_a2 = H * (units.Hartree / (units.Bohr ** 2))
    return 0.5 * (H_ev_a2 + H_ev_a2.T)


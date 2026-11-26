#!/usr/bin/env python3
"""
Challenge 05 — Publication-Quality Coronene Dimer Dispersion PES Figures
Reads the 6 unified 47-point CSV curves from ../outputs/ and creates:
  1. coronene_dimer_pes_all_methods.png (full PES + zoomed equilibrium well)
  2. coronene_dimer_dispersion_tail.png (long-range z >= 4.5 A decay / cutoff analysis)
"""
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent.parent
OUT = BASE / "outputs"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10.5, "axes.labelsize": 11.5, "axes.titlesize": 12.2,
    "legend.fontsize": 8.8, "xtick.direction": "in", "ytick.direction": "in",
})


def load_pes(csv_name):
    z, e = [], []
    with open(OUT / csv_name, encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            z.append(float(row["z_A"]))
            e.append(float(row["E_int_kJ_mol"]))
    return np.array(z), np.array(e)


def main():
    curves = [
        ("mace_off23_pes.csv",    "MACE-OFF23 (medium, native $\\omega$B97M-D3BJ)", "#1f77b4", "-",  "o"),
        ("mace_mp0_nod3_pes.csv", "MACE-MP-0 (bare, dispersion=False)",            "#ff7f0e", "--", "s"),
        ("mace_mp0_d3_pes.csv",   "MACE-MP-0 (+D3 via torch-dftd)",                "#d62728", "-.", "^"),
        ("mopac_pm7_pes.csv",     "MOPAC PM7 (damped empirical disp.)",            "#9467bd", "-",  "D"),
        ("mopac_pm6_d3h4_pes.csv","MOPAC PM6-D3H4 (analytical D3)",                "#2ca02c", "-",  "v"),
        ("gfn2_xtb_pes.csv",      "GFN2-xTB (analytical D4)",                      "#8c564b", "-",  "P"),
    ]

    data = [(lbl, col, ls, mk, *load_pes(fn)) for fn, lbl, col, ls, mk in curves]

    # Figure 1: Full PES (left) + Zoomed equilibrium well 3.0-4.2 A (right)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=300)

    for ax, xlim, ylim, title in [
        (ax1, (2.8, 10.0), (-175, 85), "Full Intermolecular PES (47 Fine $z$-Points, 2.8–10.0 Å)"),
        (ax2, (3.0, 4.2),  (-170, 20), "Equilibrium Well Detail ($\\Delta z = 0.025$ Å in 3.20–3.60 Å)"),
    ]:
        ax.axhline(0.0, color="black", lw=0.8, alpha=0.7)
        ax.axhspan(-85.8, -81.6, color="#222222", alpha=0.14, label="CCSD(T)/CBS & FN-DMC Ref. ($-81.6$ to $-85.8$ kJ/mol)")
        ax.axvline(3.38, color="#222222", ls=":", lw=1.3, label="Ref. $z_{\\mathrm{eq}} \\approx 3.38$ Å")
        for lbl, col, ls, mk, z, e in data:
            ax.plot(z, e, color=col, ls=ls, lw=2.0, marker=mk, ms=3.5, markevery=2 if xlim[1] > 5 else 1, label=lbl)
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_xlabel(r"Interplanar Separation $z$ (Å)")
        ax.set_ylabel(r"Interaction Energy $E_{\mathrm{int}}(z)$ (kJ/mol)")
        ax.set_title(title)
        ax.grid(ls=":", alpha=0.45)

    ax1.legend(loc="lower right", frameon=True, fontsize=8.0)
    ax2.legend(loc="upper right", frameon=True, fontsize=7.6)
    fig.tight_layout()
    fig.savefig(FIG / "coronene_dimer_pes_all_methods.png", dpi=300)
    plt.close(fig)

    # Figure 2: Long-range dispersion tail & cutoff behavior (4.2 - 10.0 A)
    fig2, ax = plt.subplots(figsize=(8.2, 5.0), dpi=300)
    ax.axhline(0.0, color="black", lw=0.9)
    for lbl, col, ls, mk, z, e in data:
        m = z >= 4.2
        ax.plot(z[m], e[m], color=col, ls=ls, lw=2.1, marker=mk, ms=4.5, label=lbl)
    ax.axvline(5.0, color="#1f77b4", ls=":", lw=1.1, alpha=0.7)
    ax.text(5.05, -62, "MACE-OFF23\n$r_{\\mathrm{cut}}=5.0$ Å\n($E_{\\mathrm{int}}\\equiv 0$)", color="#1f77b4", fontsize=8.5)
    ax.axvline(6.0, color="#ff7f0e", ls=":", lw=1.1, alpha=0.7)
    ax.text(6.05, -48, "MACE-MP-0\n$r_{\\mathrm{cut}}=6.0$ Å", color="#ff7f0e", fontsize=8.5)
    ax.set_xlim(4.2, 10.0)
    ax.set_ylim(-95, 12)
    ax.set_xlabel(r"Interplanar Separation $z$ (Å)")
    ax.set_ylabel(r"Interaction Energy $E_{\mathrm{int}}(z)$ (kJ/mol)")
    ax.set_title("Long-Range Tail Analysis: Finite MLIP Cutoff vs. Analytical $C_6/R^6$ Dispersion")
    ax.legend(loc="lower right", frameon=True, fontsize=8.5)
    ax.grid(ls=":", alpha=0.5)
    fig2.tight_layout()
    fig2.savefig(FIG / "coronene_dimer_dispersion_tail.png", dpi=300)
    plt.close(fig2)

    print(f"Saved: {FIG / 'coronene_dimer_pes_all_methods.png'} and {FIG / 'coronene_dimer_dispersion_tail.png'}")


if __name__ == "__main__":
    main()

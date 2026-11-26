#!/usr/bin/env python3
"""
Challenge 02 — Publication-Quality Comparative Figures for Ethane Combustion
Reads actual JSON outputs from ../outputs/ and saves 300 DPI PNGs to ../figures/.
"""
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent.parent
OUT = BASE / "outputs"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

EXPT = -1428.70  # NIST LHV (298.15 K)

plt.rcParams.update({
    "font.size": 10.5, "axes.labelsize": 11.5, "axes.titlesize": 12.5,
    "legend.fontsize": 9.5, "xtick.direction": "in", "ytick.direction": "in",
})


def load_json(name):
    return json.loads((OUT / name).read_text(encoding="utf-8"))


def main():
    d_mace = load_json("ethane_combustion_mace.json")
    d_mop = load_json("ethane_combustion_mopac.json")
    d_xtb = load_json("ethane_combustion_xtb.json")
    d_pyscf = load_json("ethane_combustion_pyscf.json")

    labels = [
        "PySCF\nB3LYP\n6-311++G**",
        "MOPAC PM7\n(ref $\\mathrm{O_2}$)",
        "MOPAC PM7\n(raw $\\mathrm{O_2}$)",
        "MACE-MP-0\n(med + D3)",
        "GFN2-xTB\n(seQM + D4)",
        "NIST Expt.\n(LHV 298 K)",
    ]
    vals = [
        d_pyscf["energetics"]["dcH_298K_kJ_mol"],
        d_mop["energetics"]["dcH_298K_ref_O2_kJ_mol"],
        d_mop["energetics"]["dcH_298K_raw_O2_kJ_mol"],
        d_mace["energetics"]["dcH_298K_kJ_mol"],
        d_xtb["energetics"]["dcH_298K_kJ_mol"],
        EXPT,
    ]
    colors = ["#1f77b4", "#2ca02c", "#98df8a", "#ff7f0e", "#d62728", "#222222"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=300)

    # Panel A: Enthalpy comparison
    x = np.arange(len(labels))
    bars = ax1.bar(x, vals, color=colors, edgecolor="black", linewidth=0.7, width=0.62)
    ax1.axhline(EXPT, color="#222222", ls="--", lw=1.3, label=f"NIST LHV = {EXPT:.1f} kJ/mol")
    for b, v in zip(bars, vals):
        ax1.text(b.get_x() + b.get_width() / 2, v - 38, f"{v:.1f}", ha="center", va="top", fontsize=9.0, fontweight="bold", color="#111111")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.8)
    ax1.set_ylabel(r"$\Delta_c H^\circ(298.15\ \mathrm{K})$ (kJ/mol)")
    ax1.set_title(r"Ethane Combustion Enthalpy: $\mathrm{C_2H_6 + \frac{7}{2}O_2 \to 2CO_2 + 3H_2O}$")
    ax1.set_ylim(min(vals) * 1.16, 0)
    ax1.legend(loc="lower right")
    ax1.grid(axis="y", ls=":", alpha=0.5)

    # Panel B: Signed error vs NIST & thermochemical decomposition (for electronic methods)
    methods_err = [
        "PySCF\nB3LYP", "MOPAC PM7\n(ref O2)", "MOPAC PM7\n(raw O2)", "MACE-MP-0\n(+D3)", "GFN2-xTB"
    ]
    errs = [v - EXPT for v in vals[:-1]]
    err_colors = ["#1f77b4", "#2ca02c", "#98df8a", "#ff7f0e", "#d62728"]
    xe = np.arange(len(methods_err))
    bars2 = ax2.bar(xe, errs, color=err_colors, edgecolor="black", linewidth=0.7, width=0.6)
    ax2.axhline(0, color="black", lw=1.0)
    for b, e in zip(bars2, errs):
        va = "bottom" if e >= 0 else "top"
        dy = 12 if e >= 0 else -12
        ax2.text(b.get_x() + b.get_width() / 2, e + dy, f"{e:+.1f}\n({100*e/abs(EXPT):+.1f}%)", ha="center", va=va, fontsize=8.5)
    ax2.set_xticks(xe)
    ax2.set_xticklabels(methods_err, fontsize=9)
    ax2.set_ylabel("Signed Error vs. NIST (kJ/mol)")
    ax2.set_title("Deviation from Experimental LHV (-1428.7 kJ/mol)")
    ax2.set_ylim(min(errs) * 1.25 - 60, max(errs) * 1.35 + 60)
    ax2.grid(axis="y", ls=":", alpha=0.5)

    fig.tight_layout()
    fig.savefig(FIG / "ethane_combustion_comparison.png", dpi=300)
    plt.close(fig)
    print(f"Saved: {FIG / 'ethane_combustion_comparison.png'}")


if __name__ == "__main__":
    main()

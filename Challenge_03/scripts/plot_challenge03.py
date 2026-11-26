#!/usr/bin/env python3
"""
Challenge 03 — Publication-Quality Comparative Figures for Propene Hydrogenation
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

EXPT = -125.11  # NIST 298.15 K

plt.rcParams.update({
    "font.size": 10.5, "axes.labelsize": 11.5, "axes.titlesize": 12.5,
    "legend.fontsize": 9.5, "xtick.direction": "in", "ytick.direction": "in",
})


def load_json(name):
    return json.loads((OUT / name).read_text(encoding="utf-8"))


def main():
    d_mace = load_json("propene_hydrogenation_mace.json")
    d_mop = load_json("propene_hydrogenation_mopac.json")
    d_xtb = load_json("propene_hydrogenation_xtb.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.0), dpi=300)

    # Panel A: Reaction enthalpy comparison across methods
    labels = [
        "MACE-OFF23\n(medium)", "MOPAC PM7\n($\\Delta_f H^\\circ(H_2)=0$)",
        "MOPAC PM7\n(raw $H_2$)", "GFN2-xTB\n(seQM + D4)", "NIST Expt.\n(298.15 K)"
    ]
    vals = [
        d_mace["energetics"]["dH_298K_kJ_mol"],
        d_mop["energetics"]["dH_298K_ref_H2_kJ_mol"],
        d_mop["energetics"]["dH_298K_raw_H2_kJ_mol"],
        d_xtb["energetics"]["dH_298K_kJ_mol"],
        EXPT,
    ]
    colors = ["#1f77b4", "#2ca02c", "#98df8a", "#d62728", "#222222"]
    x = np.arange(len(labels))
    bars = ax1.bar(x, vals, color=colors, edgecolor="black", lw=0.7, width=0.62)
    ax1.axhline(EXPT, color="#222222", ls="--", lw=1.3, label=f"NIST = {EXPT:.2f} kJ/mol")
    ax1.axhline(0, color="black", lw=0.8)
    for b, v in zip(bars, vals):
        yoff = -12 if v < 0 else 6
        va = "top" if v < 0 else "bottom"
        ax1.text(b.get_x() + b.get_width() / 2, v + yoff, f"{v:+.1f}", ha="center", va=va, fontsize=9, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=9)
    ax1.set_ylabel(r"$\Delta_r H^\circ(298.15\ \mathrm{K})$ (kJ/mol)")
    ax1.set_title(r"Propene Hydrogenation: $\mathrm{C_3H_6 + H_2 \to C_3H_8}$")
    ax1.set_ylim(min(vals) * 1.18, max(25, max(vals) + 25))
    ax1.legend(loc="lower left")
    ax1.grid(axis="y", ls=":", alpha=0.5)

    # Panel B: Thermochemical energy decomposition (MACE-OFF23 vs GFN2-xTB)
    cats = [r"$\Delta E_{\mathrm{elec}}$", r"$\Delta \mathrm{ZPE}$", r"$\Delta E_{0\mathrm{K}}$", r"$\Delta H_{\mathrm{therm}}$", r"$\Delta_r H^\circ_{298}$"]
    m_vals = [
        d_mace["energetics"]["dE_elec_kJ_mol"],
        d_mace["energetics"]["dZPE_kJ_mol"],
        d_mace["energetics"]["dE_0K_kJ_mol"],
        d_mace["energetics"]["dH_therm_kJ_mol"],
        d_mace["energetics"]["dH_298K_kJ_mol"],
    ]
    x_vals = [
        d_xtb["energetics"]["dE_elec_kJ_mol"],
        d_xtb["energetics"]["dZPE_kJ_mol"],
        d_xtb["energetics"]["dE_0K_kJ_mol"],
        d_xtb["energetics"]["dH_therm_kJ_mol"],
        d_xtb["energetics"]["dH_298K_kJ_mol"],
    ]
    xc = np.arange(len(cats))
    w = 0.36
    ax2.bar(xc - w / 2, m_vals, width=w, color="#1f77b4", edgecolor="black", lw=0.7, label="MACE-OFF23 (medium)")
    ax2.bar(xc + w / 2, x_vals, width=w, color="#d62728", edgecolor="black", lw=0.7, label="GFN2-xTB")
    ax2.axhline(0, color="black", lw=0.8)
    ax2.axhline(EXPT, color="#222222", ls="--", lw=1.2, label=f"NIST = {EXPT:.2f} kJ/mol")
    ax2.set_xticks(xc)
    ax2.set_xticklabels(cats, fontsize=10)
    ax2.set_ylabel("Energy Contribution (kJ/mol)")
    ax2.set_title("Thermochemical Decomposition (Electronic + ZPE + Thermal)")
    ax2.legend(loc="lower right")
    ax2.grid(axis="y", ls=":", alpha=0.5)

    fig.tight_layout()
    fig.savefig(FIG / "propene_hydrogenation_comparison.png", dpi=300)
    plt.close(fig)
    print(f"Saved: {FIG / 'propene_hydrogenation_comparison.png'}")


if __name__ == "__main__":
    main()

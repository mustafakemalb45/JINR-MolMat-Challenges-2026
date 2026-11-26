#!/usr/bin/env python3
"""
Challenge 04 — Publication-Quality Comparative Figures for Diels-Alder Reactions
Panel A: Challenge 04a (1,3-butadiene + acrylonitrile -> 4-cyanocyclohexene) across MACE-OFF23, MOPAC PM7, GFN2-xTB.
Panel B: Challenge 04b (1,3-butadiene + ethene -> cyclohexene) PySCF clean DFT audit (VV10=OFF for D3(BJ)) vs NIST.
"""
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent.parent
OUT = BASE / "outputs"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10.0, "axes.labelsize": 11.0, "axes.titlesize": 11.8,
    "legend.fontsize": 8.8, "xtick.direction": "in", "ytick.direction": "in",
})


def load_json(name):
    return json.loads((OUT / name).read_text(encoding="utf-8"))


def main():
    d_mace = load_json("diels_alder_acrylonitrile_mace.json")
    d_mop = load_json("diels_alder_acrylonitrile_mopac.json")
    d_xtb = load_json("diels_alder_acrylonitrile_xtb.json")
    d_audit = load_json("diels_alder_cyclohexene_pyscf_audit.json")
    fmap = {m["label"]: m["drH_298K_kJ_mol"] for m in d_audit["functional_matrix_def2_tzvp"]}
    bl = d_audit["basis_set_ladder"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 5.4), dpi=300)

    # Panel A: Challenge 04a (Acrylonitrile Diels-Alder)
    expt_a = -170.10
    lbl_a = ["MACE-OFF23\n(medium)", "MOPAC\nPM7", "GFN2-xTB\n(+D4)", "Course Ref.\n(Ex.04)"]
    val_a = [
        d_mace["energetics"]["drH_298K_kJ_mol"],
        d_mop["energetics"]["drH_298K_kJ_mol"],
        d_xtb["energetics"]["drH_298K_kJ_mol"],
        expt_a,
    ]
    col_a = ["#1f77b4", "#2ca02c", "#d62728", "#222222"]
    xa = np.arange(len(lbl_a))
    bars1 = ax1.bar(xa, val_a, color=col_a, edgecolor="black", lw=0.7, width=0.55)
    ax1.axhline(expt_a, color="#222222", ls="--", lw=1.3, label=f"Course Ref. = {expt_a:.1f} kJ/mol")
    for b, v in zip(bars1, val_a):
        ax1.text(b.get_x() + b.get_width() / 2, v - 8, f"{v:.1f}", ha="center", va="top", fontsize=9.0, fontweight="bold", color="#111111")
    ax1.set_xticks(xa)
    ax1.set_xticklabels(lbl_a)
    ax1.set_ylabel(r"$\Delta_r H^\circ(298.15\ \mathrm{K})$ (kJ/mol)")
    ax1.set_title("Challenge 04a: Butadiene + Acrylonitrile $\\to$ 4-CN-Cyclohexene")
    ax1.set_ylim(min(val_a) * 1.16, 0)
    ax1.legend(loc="lower left")
    ax1.grid(axis="y", ls=":", alpha=0.5)

    # Panel B: Challenge 04b (Ethene Diels-Alder — Clean PySCF Audit + NIST)
    expt_b = -166.70
    lbl_b = [
        "PySCF\n$\\omega$B97M-D3\ndef2-QZVP",
        "PySCF\n$\\omega$B97M-D3\ndef2-TZVP",
        "PySCF\n$\\omega$B97M-V\ndef2-TZVP",
        "PySCF\nB3LYP-D3\ndef2-TZVP",
        "PySCF\n$\\omega$B97X-D3\ndef2-TZVP",
        "PySCF\n$\\omega$B97X+D3\ndef2-SVP",
        "NIST\nExpt.",
    ]
    val_b = [
        bl["wB97M-D3(BJ)"]["def2-qzvp"]["drH_298K_kJ_mol"],
        bl["wB97M-D3(BJ)"]["def2-tzvp"]["drH_298K_kJ_mol"],
        fmap["wB97M-V/def2-TZVP (VV10)"],
        fmap["B3LYP-D3(BJ)/def2-TZVP"],
        fmap["wB97X-D3(BJ)/def2-TZVP (XC=wB97X-V)"],
        bl["wB97X_2008+D3(BJ)"]["def2-svp"]["drH_298K_kJ_mol"],
        expt_b,
    ]
    col_b = ["#4a1486", "#6a51a3", "#807dba", "#2ca02c", "#9e9ac8", "#cbc9e2", "#222222"]
    xb = np.arange(len(lbl_b))
    bars2 = ax2.bar(xb, val_b, color=col_b, edgecolor="black", lw=0.7, width=0.62)
    ax2.axhline(expt_b, color="#222222", ls="--", lw=1.3, label=f"NIST = {expt_b:.1f} kJ/mol")
    for b, v in zip(bars2, val_b):
        ax2.text(b.get_x() + b.get_width() / 2, v - 8, f"{v:.1f}", ha="center", va="top", fontsize=8.3, fontweight="bold", color="#111111")
    ax2.set_xticks(xb)
    ax2.set_xticklabels(lbl_b, fontsize=8.0)
    ax2.set_ylabel(r"$\Delta_r H^\circ(298.15\ \mathrm{K})$ (kJ/mol)")
    ax2.set_title("Challenge 04b: Butadiene + Ethene $\\to$ Cyclohexene (PySCF)")
    ax2.set_ylim(min(val_b) * 1.16, 0)
    ax2.legend(loc="lower left")
    ax2.grid(axis="y", ls=":", alpha=0.5)

    fig.tight_layout()
    fig.savefig(FIG / "diels_alder_comparison.png", dpi=300)
    plt.close(fig)
    print(f"Saved: {FIG / 'diels_alder_comparison.png'}")


if __name__ == "__main__":
    main()

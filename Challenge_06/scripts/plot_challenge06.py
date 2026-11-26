#!/usr/bin/env python3
"""
Challenge 06 — Publication-Quality Liquid Water MD Analysis Figures
Reads CSV/JSON outputs from ../outputs/ for all 4 runs (3x 4000-step + 1x 8000-step)
and generates:
  1. water_md_all_runs_overview.png (g_OO(r), single-origin MSD, multi-origin MSD, T(t))
  2. water_md_partial_rdfs_8000.png (g_OO, g_OH, g_HH for the 4.00 ps extended trajectory)
  3. water_md_observables_summary.png (bar comparison vs X-ray/Neutron/NMR benchmarks)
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
    "font.size": 10.5, "axes.labelsize": 11.2, "axes.titlesize": 12.0,
    "legend.fontsize": 8.6, "xtick.direction": "in", "ytick.direction": "in",
})


def load_csv(path):
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    return rows


def main():
    summary = json.loads((OUT / "water_md_challenge_summary.json").read_text(encoding="utf-8"))
    runs = summary["runs"]
    colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]

    # Figure 1: 2x2 overview across all 4 runs
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6), dpi=300)
    ax_rdf, ax_msd, ax_mo, ax_temp = axes.flatten()

    for r, col in zip(runs, colors):
        name = r["run_name"]
        lbl = f"{name} ({r['prod_ps']:.1f} ps)"
        lw = 2.3 if r["prod_steps"] == 8000 else 1.7

        rdf_rows = load_csv(OUT / f"{name}_rdf.csv")
        r_g = np.array([float(x["r_A"]) for x in rdf_rows])
        g_oo = np.array([float(x["g_OO"]) for x in rdf_rows])
        ax_rdf.plot(r_g, g_oo, color=col, lw=lw, label=f"{lbl}: $r_1={r['r1_A']:.2f}$ Å, $g_1={r['g1']:.2f}$")

        msd_rows = load_csv(OUT / f"{name}_msd.csv")
        t_ps = np.array([float(x["time_ps"]) for x in msd_rows])
        msd_s = np.array([float(x["msd_single_A2"]) for x in msd_rows])
        ax_msd.plot(t_ps, msd_s, color=col, lw=lw, label=f"{lbl}: $D={r['D_single_origin_1e-5_cm2_s']:.2f}$")

        t_mo = np.array([float(x["time_ps"]) for x in msd_rows if x["msd_multi_origin_A2"] != ""])
        msd_mo = np.array([float(x["msd_multi_origin_A2"]) for x in msd_rows if x["msd_multi_origin_A2"] != ""])
        ax_mo.plot(t_mo, msd_mo, color=col, lw=lw, label=f"{lbl}: $D_{{MO}}={r['D_multi_origin_1e-5_cm2_s']:.2f}$")

        th_rows = load_csv(OUT / f"{name}_thermo.csv")
        t_th = np.array([float(x["time_ps"]) for x in th_rows])
        T_th = np.array([float(x["T_K"]) for x in th_rows])
        ax_temp.plot(t_th, T_th, color=col, lw=1.2, alpha=0.82, label=f"{lbl}: $\\langle T\\rangle={r['T_mean_K']:.1f}\\pm{r['T_std_K']:.1f}$ K")

    # Decorate Panel A: g_OO(r)
    ax_rdf.axhline(1.0, color="gray", ls=":", lw=1.0)
    ax_rdf.axvline(2.80, color="#222222", ls="--", lw=1.3, label="Expt. $r_1=2.80$ Å")
    ax_rdf.axhspan(2.57, 2.80, color="#222222", alpha=0.12, label="Expt. $g(r_1)$ (2.57–2.80)")
    ax_rdf.set_xlim(2.0, 4.8)
    ax_rdf.set_ylim(0.0, 3.6)
    ax_rdf.set_xlabel(r"O$\cdots$O Distance $r$ (Å)")
    ax_rdf.set_ylabel(r"$g_{\mathrm{OO}}(r)$")
    ax_rdf.set_title("(a) Oxygen–Oxygen Radial Distribution Function $g_{\\mathrm{OO}}(r)$")
    ax_rdf.legend(loc="upper right", fontsize=7.8)
    ax_rdf.grid(ls=":", alpha=0.45)

    # Decorate Panel B: Official single-origin MSD
    t_ref = np.linspace(0.0, 4.0, 100)
    ax_msd.plot(t_ref, 6.0 * 0.230 * t_ref, color="#222222", ls="--", lw=1.6, label="Expt. NMR slope ($D=2.30$)")
    ax_msd.axvline(0.5, color="gray", ls="-.", lw=1.0)
    ax_msd.set_xlabel("Production Time $t$ (ps)")
    ax_msd.set_ylabel(r"Single-Origin MSD(t) ($\mathrm{\AA}^2$)")
    ax_msd.set_title("(b) Single-Origin Oxygen MSD ($D$ in $10^{-5}\\ \\mathrm{cm}^2/\\mathrm{s}$)")
    ax_msd.legend(loc="upper left", fontsize=8.0)
    ax_msd.grid(ls=":", alpha=0.45)

    # Decorate Panel C: Multi-origin MSD
    t_ref_mo = np.linspace(0.0, 2.0, 100)
    ax_mo.plot(t_ref_mo, 6.0 * 0.230 * t_ref_mo, color="#222222", ls="--", lw=1.6, label="Expt. NMR ($D=2.30$)")
    ax_mo.set_xlabel("Lag Time $\\Delta t$ (ps)")
    ax_mo.set_ylabel(r"Multi-Origin MSD($\Delta t$) ($\mathrm{\AA}^2$)")
    ax_mo.set_title("(c) Time-Origin-Averaged Oxygen MSD ($D_{\\mathrm{MO}}$ in $10^{-5}\\ \\mathrm{cm}^2/\\mathrm{s}$)")
    ax_mo.legend(loc="upper left", fontsize=8.0)
    ax_mo.grid(ls=":", alpha=0.45)

    # Decorate Panel D: Temperature stability
    ax_temp.axhline(300.0, color="#222222", ls="--", lw=1.3, label="Target $T=300$ K")
    ax_temp.axhspan(300.0 - 25.0, 300.0 + 25.0, color="#222222", alpha=0.09, label=r"Canonical $\pm\sigma_T$ ($\pm 25.0$ K)")
    ax_temp.set_xlabel("Production Time $t$ (ps)")
    ax_temp.set_ylabel("Instantaneous Temperature $T$ (K)")
    ax_temp.set_title("(d) Canonical NVT Langevin Temperature Stability")
    ax_temp.legend(loc="lower right", fontsize=7.6)
    ax_temp.grid(ls=":", alpha=0.45)

    fig.tight_layout()
    fig.savefig(FIG / "water_md_all_runs_overview.png", dpi=300)
    plt.close(fig)

    # Figure 2: Partial RDFs (g_OO, g_OH, g_HH) for extended 8000-step trajectory
    run8k = [r for r in runs if r["prod_steps"] == 8000][0]
    rdf8 = load_csv(OUT / f"{run8k['run_name']}_rdf.csv")
    r_g = np.array([float(x["r_A"]) for x in rdf8])
    g_oo = np.array([float(x["g_OO"]) for x in rdf8])
    g_oh = np.array([float(x["g_OH"]) for x in rdf8])
    g_hh = np.array([float(x["g_HH"]) for x in rdf8])

    fig2, ax = plt.subplots(figsize=(8.6, 5.0), dpi=300)
    ax.plot(r_g, g_oo, color="#1f77b4", lw=2.2, label=f"$g_{{\\mathrm{{OO}}}}(r)$ ($r_1={run8k['r1_A']:.2f}$ Å, $g_1={run8k['g1']:.2f}$, $n_{{3.30}}={run8k['n_coord_OO_r330A']:.2f}$)")
    ax.plot(r_g, g_oh, color="#d62728", lw=2.0, label="$g_{\\mathrm{OH}}(r)$ (H-bond peak $\\approx 1.8$ Å)")
    ax.plot(r_g, g_hh, color="#2ca02c", lw=1.9, label="$g_{\\mathrm{HH}}(r)$")
    ax.axhline(1.0, color="gray", ls=":", lw=1.0)
    ax.set_xlim(1.2, 4.8)
    ax.set_ylim(0.0, 3.6)
    ax.set_xlabel("Interatomic Distance $r$ (Å)")
    ax.set_ylabel("Radial Distribution Function $g(r)$")
    ax.set_title("Partial Radial Distribution Functions — Extended 4.00 ps Trajectory (8,000 steps)")
    ax.legend(loc="upper right")
    ax.grid(ls=":", alpha=0.45)
    fig2.tight_layout()
    fig2.savefig(FIG / "water_md_partial_rdfs_8000.png", dpi=300)
    plt.close(fig2)

    print(f"Saved: {FIG / 'water_md_all_runs_overview.png'} and {FIG / 'water_md_partial_rdfs_8000.png'}")


if __name__ == "__main__":
    main()

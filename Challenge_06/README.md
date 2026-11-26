# Challenge 06 — Molecular Dynamics of Ambient Liquid Water and Experimental Validation

**Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)  
**School:** JINR BLTP One-Day Hybrid School on Molecular and Materials Modeling (20 November 2026)  
**Instructors:** Miroslav Iliaš & Dipayan Sen  
**Audit Classification:** `PASS WITH LIMITATIONS` *(All four instructor-required runs plus one supplemental audit run executed cleanly and verified; physical limitations of the short, strongly damped 32-molecule NVT protocol are explicitly quantified below.)*

---

## 1. Official Challenge Requirements

From `exercise_06/README.md` in the official course repository (`commit 7e295b8`):

> *"Run the MD script 3 times, extract observables and compare against experimental data.*
> *Also increase `prod_steps = 8000`, run the MD simulator once, extract observables and compare calculated results against experimental data."*

All four instructor-required trajectories (`run1_4000_seed42`, `run2_4000_seed137`, `run3_4000_seed2026`, `run4_8000_seed42`) were executed following `exercise_06/md_liquid_water_mace.py` and preserved unmodified. During the independent scientific audit, one additional diagnostic trajectory (`audit_eq4000_prod16000_gamma0001`, 2.0 ps equilibration + 8.0 ps production at 10× weaker friction) was executed to test equilibration and thermostat sensitivity directly.

---

## 2. Scientific Background

Ambient liquid water ($\rho = 0.997\text{ g/cm}^3$ at $298.15\text{–}300\text{ K}$) is structured by a dynamic tetrahedral hydrogen-bond network:
- **Radial Distribution Function $g_{\mathrm{OO}}(r)$:** Experimentally determined by X-ray scattering (Skinner et al., *J. Chem. Phys.* **138**, 074506, 2013, [doi:10.1063/1.4790861](https://doi.org/10.1063/1.4790861)) and neutron diffraction (Soper, *ISRN Phys. Chem.* **2013**, 279463, 2013, [doi:10.1155/2013/279463](https://doi.org/10.1155/2013/279463)), giving a first solvation peak at $r_1 = 2.80\text{ \AA}$, peak height $g_{\mathrm{OO}}(r_1) = 2.57\text{–}2.80$, and first-shell coordination number $n_{\mathrm{OO}}(r \le 3.30\text{ \AA}) \approx 4.3\text{–}4.7$.
- **Self-Diffusion Coefficient $D$:** Measured by pulsed-field-gradient NMR as $D_{\mathrm{expt}} = 2.30 \times 10^{-5}\text{ cm}^2/\text{s}$ at $298.15\text{ K}$ (Holz, Heil & Sacco, *Phys. Chem. Chem. Phys.* **2**, 4740–4742, 2000, [doi:10.1039/B005319H](https://doi.org/10.1039/B005319H)). In the long-time Fickian diffusive regime ($\mathrm{MSD}(\Delta t) \propto \Delta t^\alpha$ with $\alpha = 1$), the Einstein relation gives:
  $$D = \lim_{\Delta t \to \infty} \frac{1}{6\,\Delta t}\left\langle \left|\mathbf{r}_{\mathrm{O}}(t_0 + \Delta t) - \mathbf{r}_{\mathrm{O}}(t_0)\right|^2 \right\rangle$$
- **Finite-Size Hydrodynamic Estimate (Yeh–Hummer):** Under periodic boundary conditions in a cubic box of edge $L$, hydrodynamic self-interaction suppresses the periodic self-diffusion coefficient $D_{\mathrm{PBC}}(L)$ relative to the infinite-system limit $D_\infty$ (Yeh & Hummer, *J. Phys. Chem. B* **108**, 15873–15879, 2004, [doi:10.1021/jp0477147](https://doi.org/10.1021/jp0477147)):
  $$D_{\infty} = D_{\mathrm{PBC}}(L) + \frac{k_B T\,\xi}{6\pi \eta L}, \qquad \xi = 2.837297$$
  Using experimental shear viscosity $\eta_{\mathrm{expt}}(300\text{ K}) \approx 0.854\text{ mPa}\cdot\text{s}$ and $L = 9.865\text{ \AA}$ yields $\Delta D_{\mathrm{YH,est}} = +0.74 \times 10^{-5}\text{ cm}^2/\text{s}$. **Important caveat:** Because the shear viscosity $\eta_{\mathrm{MACE}}$ of `MACE-OFF23 (small)` was not directly computed via Green–Kubo or non-equilibrium MD, $\Delta D_{\mathrm{YH,est}}$ is an approximate finite-size correction rather than an exact model-consistent extrapolation.

---

## 3. Computational Methodology

Following `exercise_06/md_liquid_water_mace.py`, the four official simulations were executed on the **NVIDIA RTX 5090 Laptop GPU (`sm_120`)** via `scripts/run_water_md_challenge.py`:
- **System:** Periodic cubic box ($L = 9.865\text{ \AA}$, exact density $\rho = 0.9971\text{ g/cm}^3$) containing $32\ \mathrm{H_2O}$ molecules ($96\text{ atoms}$) initialized on a $4 \times 4 \times 2$ lattice with randomized Euler orientations (matching the course script, without pre-MD geometry minimization).
- **Potential:** `MACE-OFF23 (small)` in `float32` precision on CUDA (trained on $\omega\text{B97M-D3(BJ)/def2-TZVPPD}$).
- **Ensemble & Integrator:** Canonical ($NVT$) Langevin thermostat at $T = 300\text{ K}$, friction $\gamma = 0.01\text{ fs}^{-1}$ ($\tau = 100\text{ fs}$), timestep $\Delta t = 0.5\text{ fs}$, initial Maxwell–Boltzmann velocities + `Stationary` + `FixCom()` ($N_{\mathrm{dof}} = 3N - 3 = 285$, analytical canonical $\sigma_T = T\sqrt{2/N_{\mathrm{dof}}} = 25.13\text{ K}$).
- **Official Course Protocol:**
  - **Runs 1–3 (`prod_steps = 4000`):** 1,000 steps ($0.50\text{ ps}$) equilibration + 4,000 steps ($2.00\text{ ps}$) production sampled every 10 steps ($5\text{ fs}$, 400 frames), deterministic seeds `42`, `137`, `2026`.
  - **Run 4 (`prod_steps = 8000`):** 1,000 steps ($0.50\text{ ps}$) equilibration + 8,000 steps ($4.00\text{ ps}$) production sampled every 10 steps ($5\text{ fs}$, 800 frames), `seed = 42`.
- **Supplemental Audit Run (`scripts/run_water_md_audit_supplemental.py`):** 4,000 steps ($2.00\text{ ps}$) equilibration + 16,000 steps ($8.00\text{ ps}$) production at $10\times$ weaker Langevin friction ($\gamma = 0.001\text{ fs}^{-1}$, $\tau = 1.0\text{ ps}$, `seed = 999`), starting from the same un-minimized cubic lattice to test whether extending equilibration with weaker friction suffices without energy minimization.
- **Observables Extracted:**
  1. Instantaneous $T(t)$, $E_\mathrm{pot}(t)$, $E_\mathrm{kin}(t)$ (`outputs/*_thermo.csv`).
  2. Partial RDFs $g_\mathrm{OO}(r)$, $g_\mathrm{OH}(r)$, $g_\mathrm{HH}(r)$ (`rmax = 4.80 Å`, 120 bins, standard spherical-shell normalization verified by $g_{\mathrm{OO}}(r \ge 4.2\text{ \AA}) \approx 1.00\text{–}1.04$), peak position $r_1$, peak height $g_\mathrm{OO}(r_1)$, and **two explicitly distinguished first-shell coordination numbers**:
     - `n_coord_OO_r330A`: integrated to the fixed experimental benchmark cutoff $r \le 3.30\text{ \AA}$.
     - `n_coord_OO_rmin1`: integrated to each trajectory's dynamic first minimum $r \le r_{\min,1}$ ($3.42\text{–}3.82\text{ \AA}$).
  3. Periodic-unwrapped oxygen MSD (`max_O_step <= 0.097 Å` per 5 fs frame, confirming exact minimum-image unwrapping without wrapping artifacts), yielding single-origin $D_\mathrm{single}$ ($t \ge 0.50\text{ ps}$), multi-origin $D_\mathrm{MO}$ ($0.40\text{ ps} \le \Delta t \le t_\mathrm{prod}/2$), log-log diffusive exponent $\alpha_\mathrm{MO}$, and Yeh–Hummer-estimated $D_\mathrm{MO} + \Delta D_\mathrm{YH,est}$.

---

## 4. Software and Model Versions

| Component | Version / Detail |
| :--- | :--- |
| **Model** | `MACE-OFF23 (small)`, `float32`, `mace-torch 0.3.17` |
| **Framework** | `PyTorch 2.11.0+cu128`, `ASE 3.29.0`, `NumPy 2.4.6` (Intel MKL) |
| **GPU Hardware** | NVIDIA GeForce RTX 5090 Laptop GPU (`sm_120`, 24 GB VRAM) |
| **Observed Throughput** | $22.0\text{–}26.7\text{ steps/s}$ (~$3.1\text{–}3.8\text{ min}$ per 5,000-step run; $6.7\text{ min}$ for 9,000-step run; $15.0\text{ min}$ for 20,000-step audit run) |

---

## 5. Execution Instructions

```powershell
$EnvRoot = "<PATH_TO_CONDA_ENVS>"
$env:TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD = "1"
& "$EnvRoot\molmatmodel\python.exe" Challenge_06\scripts\run_water_md_challenge.py --mode all
& "$EnvRoot\molmatmodel\python.exe" Challenge_06\scripts\plot_challenge06.py
# Optional supplemental audit diagnostic (2.0 ps eq + 8.0 ps prod, gamma = 0.001 fs^-1):
& "$EnvRoot\molmatmodel\python.exe" Challenge_06\scripts\run_water_md_audit_supplemental.py
```

---

## 6. Numerical Results

### 6.1 Summary Across All Instructor-Required Runs vs. Experimental Benchmarks

| Run / Ensemble | Prod. Time (ps) | $\langle T \rangle \pm \sigma_T$ (K) | $r_1$ ($\text{\AA}$) | $g_\mathrm{OO}(r_1)$ | $n_\mathrm{OO}(\le 3.30\text{ \AA})$ | $r_{\min,1}$ ($\text{\AA}$) / $n_\mathrm{OO}(\le r_{\min,1})$ | $D_\mathrm{single}$ ($10^{-5}\text{ cm}^2/\text{s}$) | $D_\mathrm{MO}$ ($10^{-5}\text{ cm}^2/\text{s}$) | $D_\mathrm{MO} + \Delta D_\mathrm{YH,est}$ ($10^{-5}\text{ cm}^2/\text{s}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Run 1 (`seed=42`)** | $2.00$ | $302.6 \pm 23.2$ | $2.78$ | $2.78$ | $4.534$ | $3.42$ / $5.046$ | $0.37$ | $1.28$ | $2.02$ |
| **Run 2 (`seed=137`)** | $2.00$ | $294.9 \pm 22.2$ | $2.82$ | $2.44$ | $4.468$ | $3.78$ / $6.995$ | $1.62$ | $2.07$ | $2.81$ |
| **Run 3 (`seed=2026`)** | $2.00$ | $300.1 \pm 27.2$ | $2.86$ | $2.27$ | $4.356$ | $3.82$ / $7.361$ | $1.43$ | $1.87$ | $2.61$ |
| **Mean $\pm$ SD (3 $\times$ 4,000)** | **$2.00$** | **$299.2 \pm 3.9$** | **$2.82 \pm 0.04$** | **$2.50 \pm 0.26$** | **$4.453 \pm 0.090$** | **$6.467 \pm 1.244$** | **$1.14 \pm 0.68$** | **$1.74 \pm 0.41$** | **$2.48 \pm 0.41$** |
| **Run 4 (`prod_steps=8000`)** | **$4.00$** | **$296.9 \pm 24.0$** | **$2.82$** | **$2.70$** | **$4.570$** | **$3.62$ / $6.182$** | **$0.30$** | **$1.03$** | **$1.77$** |
| **Experimental Reference** | — | $298.15$ ($\sigma_T^\mathrm{th}=25.1$) | **$2.80$** | **$2.57\text{–}2.80$** | **$4.3\text{–}4.7$** | — *(cutoff-dependent)* | **$2.30$** *(NMR)* | **$2.30$** *(NMR)* | **$2.30$** *(NMR)* |

*Coordination-number note:* Both definitions are stored separately in `outputs/water_md_challenge_summary.json` (`n_coord_OO_r330A` and `n_coord_OO_rmin1`). Because the shallow first minimum $r_{\min,1}$ fluctuates across $3.42\text{–}3.82\text{ \AA}$ on noisy 2–4 ps 32-molecule RDFs, integrating to $r_{\min,1}$ varies widely ($5.05\text{–}7.36$), whereas integrating to the standard fixed cutoff $r = 3.30\text{ \AA}$ is tightly reproducible ($4.453 \pm 0.090$; $4.570$ at 8,000 steps) and directly comparable to the $4.3\text{–}4.7$ experimental range.

### 6.2 Independent MD Audit Diagnostics (Equilibration, Unwrapping, Normalization & Diffusive Scaling)

| Trajectory | Max COM Drift ($\text{\AA}$) | Max O Step / 5 fs ($\text{\AA}$) | $\Delta\langle E_\mathrm{pot}\rangle$ ($t>0.5\text{ ps}$ vs $\le 0.5\text{ ps}$, eV) | $g_\mathrm{OO}(r \ge 4.2\text{ \AA})$ | $\alpha_\mathrm{MO}$ (log-log slope) | $\mathrm{MSD}_\mathrm{MO}$ at Fit End ($\text{\AA}^2$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `run1_4000_seed42` | $1.54 \times 10^{-13}$ | $0.0814$ | $-0.6275$ | $1.0214$ | $0.612$ | $1.085$ ($\Delta t = 1.0\text{ ps}$) |
| `run2_4000_seed137` | $1.97 \times 10^{-13}$ | $0.0875$ | $-0.4488$ | $0.9998$ | $0.862$ | $1.344$ ($\Delta t = 1.0\text{ ps}$) |
| `run3_4000_seed2026` | $1.41 \times 10^{-13}$ | $0.0965$ | $-0.1515$ | $1.0226$ | $0.762$ | $1.330$ ($\Delta t = 1.0\text{ ps}$) |
| `run4_8000_seed42` | $1.89 \times 10^{-13}$ | $0.0863$ | $-0.5468$ | $1.0411$ | $0.553$ | $1.704$ ($\Delta t = 2.0\text{ ps}$) |
| `audit_eq4000_prod16000_gamma0001` *(supplemental, 2 ps eq + 8 ps prod)* | $< 10^{-12}$ | $< 0.10$ | $-1.3063$ *(first 4 ps vs last 4 ps)* | $\sim 1.00$ | $0.579$ ($1\text{–}4\text{ ps}$) | $5.267$ ($\Delta t = 4.0\text{ ps}$) |

**Supplemental Low-Friction Diagnostic Summary (`outputs/water_md_audit_supplemental.json`, `seed=999`, $\gamma = 0.001\text{ fs}^{-1}$, wall time $897.5\text{ s}$):**
- End of 2.0 ps equilibration: $T = 516.7\text{ K}$ (incomplete cooling of the un-minimized cubic lattice steric clashes under weak damping $\tau = 1.0\text{ ps}$).
- Production (8.0 ps): $\langle T \rangle = 325.7 \pm 61.3\text{ K}$, $E_\mathrm{pot}$ drifted from $-66607.81\text{ eV}$ (first 4 ps) to $-66609.12\text{ eV}$ (last 4 ps; $\Delta E_\mathrm{pot} = -1.306\text{ eV}$), $r_1 = 2.82\text{ \AA}$, $g_1 = 2.543$, $n_\mathrm{OO}(3.30\text{ \AA}) = 4.344$, $D_\mathrm{MO}(1\text{–}4\text{ ps}) = 1.564 \times 10^{-5}\text{ cm}^2/\text{s}$ ($D_\mathrm{MO} + \Delta D_\mathrm{YH,est} = 2.304 \times 10^{-5}\text{ cm}^2/\text{s}$, $\alpha = 0.579$).

---

## 7. Figures and Tables

![Liquid Water MD Overview Across All 4 Runs](figures/water_md_all_runs_overview.png)

*Figure 1: Four-panel comparison of the three 4,000-step runs and the extended 8,000-step trajectory: (a) oxygen–oxygen radial distribution function $g_\mathrm{OO}(r)$ vs. X-ray/neutron benchmarks; (b) single-origin MSD showing high trajectory-to-trajectory variance; (c) multi-origin MSD; (d) instantaneous temperature $T(t)$ within the canonical $300 \pm 25.1\text{ K}$ fluctuation band.*

![Partial RDFs for Extended 8000-Step Trajectory](figures/water_md_partial_rdfs_8000.png)

*Figure 2: Partial radial distribution functions $g_\mathrm{OO}(r)$, $g_\mathrm{OH}(r)$ (intermolecular hydrogen-bond peak near $1.85\text{ \AA}$), and $g_\mathrm{HH}(r)$ for the extended 4.00 ps (`prod_steps = 8000`) trajectory.*

---

## 8. Validation Against Appropriate References

1. **Numerical Implementation Integrity:**
   - Center-of-mass momentum constraint (`FixCom()`) held to $\le 1.97 \times 10^{-13}\text{ \AA}$ across all trajectories.
   - Oxygen per-frame displacement never exceeded $0.097\text{ \AA} \ll L/2 = 4.93\text{ \AA}$, proving minimum-image periodic unwrapping is exact with zero box-jump artifacts.
   - Large-$r$ RDF normalization converges to $g_\mathrm{OO}(r \ge 4.2\text{ \AA}) = 1.000\text{–}1.041$, confirming correct pair-density normalization.
   - **Trajectory Independence Audit (`run1` vs `run4`):** Although both `run1_4000_seed42` and `run4_8000_seed42` started from `seed=42`, non-associative CUDA `float32` floating-point reductions caused chaotic divergence during the 1,000 equilibration steps, producing a frame-0 atomic RMSD of $0.0598\text{ \AA}$ between the two production starts. Thus `run4` sampled a distinct phase-space branch rather than duplicating the first 2.0 ps of `run1`.
2. **Liquid Structure vs. X-ray & Neutron Diffraction:**
   - The 3-run 4,000-step ensemble gives $r_1 = 2.82 \pm 0.04\text{ \AA}$ ($+0.02\text{ \AA}$ vs. Skinner/Soper $2.80\text{ \AA}$), $g_\mathrm{OO}(r_1) = 2.50 \pm 0.26$, and $n_\mathrm{OO}(3.30\text{ \AA}) = 4.45 \pm 0.09$.
   - The 8,000-step ($4.00\text{ ps}$) trajectory yields $r_1 = 2.82\text{ \AA}$, $g_\mathrm{OO}(r_1) = 2.70$ (within the experimental $2.57\text{–}2.80$ band), and $n_\mathrm{OO}(3.30\text{ \AA}) = 4.57$ (within $4.3\text{–}4.7$).
3. **Self-Diffusion Coefficient vs. NMR:**
   - Single-origin MSD (`D_single`) ranges from $0.30$ to $1.62 \times 10^{-5}\text{ cm}^2/\text{s}$ (3-run mean $1.14 \pm 0.68$), illustrating why single-origin MSD on 32 molecules over 2–4 ps has high statistical variance.
   - Multi-origin MSD (`D_MO`) reduces the 3-run scatter to $1.74 \pm 0.41 \times 10^{-5}\text{ cm}^2/\text{s}$ ($1.03$ for the 4.0 ps run). Applying the approximate experimental-viscosity Yeh–Hummer shift ($\Delta D_\mathrm{YH,est} = +0.74$) yields $2.48 \pm 0.41$ (3-run mean) and $1.77 \times 10^{-5}\text{ cm}^2/\text{s}$ (4.0 ps run), compared with $2.30 \times 10^{-5}\text{ cm}^2/\text{s}$ (Holz et al., 2000).

---

## 9. Discussion of Uncertainties and Limitations

1. **Incomplete Equilibration from Un-Minimized Initial Lattice:** All four official trajectories show a negative potential-energy drift of $-0.15$ to $-0.63\text{ eV}$ between $t \le 0.5\text{ ps}$ and $t > 0.5\text{ ps}$ of production, proving that $0.50\text{ ps}$ (`equil_steps = 1000`) from an un-minimized $4 \times 4 \times 2$ cubic lattice is too short for full structural relaxation. The supplemental diagnostic run (`gamma = 0.001 fs^-1`) demonstrated that simply weakening friction and extending equilibration to $2.0\text{ ps}$ *without* prior energy minimization leaves the lattice-melt excess energy un-drained ($T = 516.7\text{ K}$ after $2.0\text{ ps}$, $\langle T \rangle = 325.7\text{ K}$, $\Delta E_\mathrm{pot} = -1.31\text{ eV}$). A production-grade protocol requires: (i) initial geometry minimization (BFGS/L-BFGS) to remove steric clashes, (ii) strong-coupling thermalization for $2\text{–}5\text{ ps}$, and (iii) $NVE$ or weakly coupled ($\tau \ge 1\text{ ps}$) production.
2. **Subdiffusive Regime on 2–4 ps Timescales ($\alpha_\mathrm{MO} < 1$):** Across all four official runs, the log-log MSD exponent lies in $\alpha_\mathrm{MO} = 0.553\text{–}0.862 < 1.0$, and total oxygen MSD reaches only $1.1\text{–}1.7\text{ \AA}^2$ (less than half of a molecular diameter squared). Even in the supplemental 8 ps run ($\mathrm{MSD}(4\text{ ps}) = 5.27\text{ \AA}^2$), $\alpha = 0.579$ remains subdiffusive. Consequently, all reported $D$ values represent **apparent short-time cage-escape diffusivities**, not converged long-time Fickian self-diffusion constants. Quantitative convergence requires $\ge 50\text{–}200\text{ ps}$ production in $NVE$ with $\ge 64\text{–}128$ molecules.
3. **Strong Langevin Friction ($\gamma = 0.01\text{ fs}^{-1}$):** The course script's $\tau = 100\text{ fs}$ Langevin damping introduces viscous drag on translational dynamics; transport properties should ideally be extracted from $NVE$ trajectories rather than strongly damped Langevin dynamics.
4. **Finite-Size Effects, Viscosity Assumption & Classical Nuclei:** A 32-molecule box ($L = 9.865\text{ \AA}$) restricts RDF evaluation to $r_{\max} = L/2 \approx 4.9\text{ \AA}$ and imposes strong hydrodynamic drag. The Yeh–Hummer estimate uses experimental $\eta = 0.854\text{ mPa}\cdot\text{s}$ rather than the uncomputed `MACE-OFF23 (small)` shear viscosity. Finally, classical nuclear MD omits nuclear quantum effects (zero-point motion and proton tunneling), which slightly soften $g_\mathrm{OO}(r)$ and affect water transport.

---

## 10. Conclusions

All four instructor-required GPU-accelerated `MACE-OFF23 (small)` NVT MD runs ($3 \times 4,000$ production steps + $1 \times 8,000$ production steps) plus one supplemental 10 ps diagnostic run executed cleanly on the RTX 5090 Laptop GPU with verified COM conservation, exact periodic unwrapping, and proper RDF normalization. Structural observables reproduce X-ray/neutron scattering benchmarks well ($r_1 = 2.82\text{ \AA}$ vs. $2.80\text{ \AA}$; $g_\mathrm{OO}(r_1) = 2.70$ and $n_\mathrm{OO} = 4.57$ at 8,000 steps). However, independent audit diagnostics demonstrate that the instructor's 0.50 ps equilibration leaves residual potential-energy drift and that 2–4 ps strongly damped trajectories remain in the subdiffusive crossover regime ($\alpha_\mathrm{MO} = 0.55\text{–}0.86$), so extracted diffusion constants should be interpreted as preliminary estimates rather than converged Fickian transport coefficients.

---

*Academic Integrity Disclosure:* An AI assistant assisted with multi-run automation, audit diagnostics, multi-origin MSD/Yeh–Hummer analysis, figure generation, and documentation drafting; all five MD trajectories (44,000 total force-evaluation steps on 96 atoms) were genuinely executed locally on the participant's RTX 5090 GPU and preserved in `outputs/`.

# Final Independent Scientific, Computational & Reproducibility Audit Report

- **Project:** `JINR-MolMat-Challenges-2026` — BLTP JINR Molecular & Materials Modeling School (20 November 2026)
- **Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye)
- **Official Course Reference:** `Schools-on-Molecular-Materials-Modeling/Molecular-and-Materials-Modeling-2026-November` (`commit 7e295b80ffc7ee097865093b302a4637fbea3387`, verified clean and unmodified)
- **Audit Date:** 2026-11-26
- **Review Package:** `D:\JINR-MolMat-2026\JINR_MolMat_Challenges_2026_FINAL_REVIEW.zip`

---

## 1. Executive Classification Matrix

| Component / Challenge | Classification | Justification |
| :--- | :---: | :--- |
| **Challenge 01** (Environment & GPU Verification) | **PASS WITH LIMITATIONS** | Native Blackwell RTX 5090 (`sm_120`) FP64 parity, `MACE-OFF23`, `MACE-MP-0+D3`, `MOPAC 23.2.5`, `xTB 6.7.1`, and `PySCF 2.15.1+D3(BJ)` all **PASS**. `NWChem`, optional `Quantum ESPRESSO`, and optional `ALIGNN/DGL` are **BLOCKED** on native `win-64` without WSL2. |
| **Challenge 02** (Ethane Combustion Enthalpy) | **PASS WITH LIMITATIONS** | `MACE-MP-0+D3`, `MOPAC PM7` (ref & raw $\mathrm{O_2}$), `GFN2-xTB`, and `PySCF B3LYP/6-311++G**` all **PASS** (`16/16 n_imag = 0`, verified from raw JSONs). `NWChem` is **BLOCKED** on native `win-64`; identical `B3LYP/6-311++G**` all-electron DFT executed via `PySCF`. |
| **Challenge 03** (Propene Hydrogenation Enthalpy) | **PASS** | All 3 required methods (`MACE-OFF23`, `MOPAC PM7`, `GFN2-xTB`) **PASS** (`9/9 n_imag = 0`), propene `C3H6_Cs` isomer verified, both raw and reference $\mathrm{H_2}$ MOPAC results preserved, NIST/ATcT references verified to $0.03\text{ kJ/mol}$. |
| **Challenge 04** (Diels–Alder: Acrylonitrile + PySCF Parent) | **PASS WITH LIMITATIONS** | All 15/15 optimizations (`04a` + `04b`) converged with `n_imag = 0`. Clean `VV10=OFF` `ωB97M-D3(BJ)/def2-QZVP` (`-170.87 kJ/mol`, `-2.50%`) and quantitative BSSE vs. BSIE audit **PASS**. Limitations: 4-cyanocyclohexene lacks a NIST WebBook gas-phase $\Delta_f H^\circ$ entry (explicitly attributed to course README), and conformational sampling is restricted to `eq`/`ax` half-chair conformers. |
| **Challenge 05** (Coronene Dimer Dispersion Scan) | **PASS WITH LIMITATIONS** | All 6 methods $\times$ 47 fine $z$-points converged with reproducible cubic-spline minima and full dispersion-tail diagnostics. Limitation: constrained 1D rigid-monomer slip-stacked scan ($\Delta x = 1.42\text{ \AA}$), not an unconstrained 216-DOF global dimer minimum. |
| **Challenge 06** (Liquid Water NVT MD) | **PASS WITH LIMITATIONS** | All 4 instructor-required runs + 1 supplemental 10 ps audit run executed cleanly on GPU with exact COM conservation, exact periodic unwrapping, and sound RDF normalization. Limitations: instructor's 0.50 ps equilibration leaves $-0.15\text{ to }-0.63\text{ eV}$ $E_\mathrm{pot}$ drift, 2–4 ps strongly damped trajectories remain subdiffusive ($\alpha_\mathrm{MO} = 0.55\text{–}0.86$), and Yeh–Hummer uses experimental viscosity rather than computed model viscosity. |
| **Software Backends: `NWChem`, `QE`, `ALIGNN/DGL`** | **BLOCKED** | Verified native `win-64` unavailability / ABI incompatibility without unauthorized WSL2 installation or system modification. |
| **Any Failed / Unresolved Scientific Error** | **NONE (`0 FAIL`)** | Earlier `VV10+D3` double-counting bug in `Challenge_04b` benchmark was caught, corrected, rerun cleanly, and superseded buggy files deleted. |

---

## 2. Point-by-Point Audit Verification (Items 1–16)

### Item 1 — Verification Against Latest Official Instructor Repository
- Confirmed `D:\JINR-MolMat-2026\materials\Molecular-and-Materials-Modeling-2026-November` is clean (`git status` empty) at upstream HEAD `commit 7e295b80ffc7ee097865093b302a4637fbea3387`.
- Every exact Challenge prompt from `exercise_01` through `exercise_06` READMEs was cross-checked verbatim:
  - Ex. 01: re-run Conda checks (MACE, MOPAC, NWChem; plus optional QE/ALIGNN in syllabus).
  - Ex. 02: ethane combustion (not methane), comparing MACE-MP-0+D3, MOPAC PM7, GFN2-xTB, and NWChem/DFT.
  - Ex. 03: propene hydrogenation (not ethene), comparing MACE-OFF23, MOPAC PM7, and GFN2-xTB.
  - Ex. 04: 1,3-butadiene + acrylonitrile $\to$ 4-cyanocyclohexene (`04a`) AND parent Diels–Alder via PySCF (`04b`).
  - Ex. 05: coronene dimer with finer $z$-grid spacing and dispersion evaluation across MACE/MOPAC/xTB.
  - Ex. 06: $3 \times$ `prod_steps = 4000` + $1 \times$ `prod_steps = 8000` liquid water MD and comparison to experiment.

### Item 2 — Direct Verification from Raw Numerical Outputs
- Independent Python verification directly parsed every `Challenge_02..06/outputs/*.json`, `*.csv`, and `*.traj` file:
  - All stoichiometric sums in Challenges 02–04 recomputed from individual species $E_\mathrm{elec}$, ZPE, and thermal enthalpies match reported $\Delta_r H^\circ_{298}$ to $< 10^{-6}\text{ kJ/mol}$.
  - All 40/40 optimized molecular species across Challenges 02–04 verified `n_imag == 0` directly from raw frequency records.
  - All 6 $\times$ 47 Challenge 05 CSV interaction curves and Challenge 06 CSV/trajectory observables verified directly against raw files.

### Item 3 — GFN2-xTB Thermochemistry, Oxygen Spin & Reference State Audit
- **API Behavior Verified:** Direct testing showed `xtb-python`'s `XTB` ASE calculator ignores the `uhf=` keyword argument and reads `Atoms.initial_magnetic_moments` instead. Because `ase.build.molecule("O2")` initializes `initial_magnetic_moments = [1.0, 1.0]`, the Challenge 02 calculation evaluated 2 unpaired electrons (`E(O2) = -215.034769 eV` on G2 geometry), matching `xtb 6.7.1 CLI --gfn 2 --uhf 2` (`-7.9023820645 Eh = -215.034769 eV`) to full precision.
- **Spin-Polarization Limitation:** Standard GFN2-xTB is spin-restricted open-shell (non-spin-polarized by default), placing triplet $\mathrm{O_2}$ (`uhf=2`, `-215.034769 eV`) $+6.92\text{ kJ/mol}$ *above* closed-shell singlet $\mathrm{O_2}$ (`uhf=0`, `-215.106446 eV`).
- **Root Cause of $-52.23\%$ Combustion Deviation:** Even shifting $\mathrm{O_2}$ by $3.5 \times 6.92 = 24.2\text{ kJ/mol}$ changes the reaction enthalpy by only $1.7\%$. Testing GFN1-xTB produced an even larger error ($-2653.8\text{ kJ/mol}$). Thus the $-746.16\text{ kJ/mol}$ ethane combustion error (mirroring the official methane error of $-52.4\%$) is an intrinsic consequence of GFN-xTB's tight-binding parameterization for geometries, frequencies, and non-covalent interactions rather than atomization/redox thermochemistry.

### Items 4 & 5 — DFT Functional Implementation, LibXC IDs, Dispersion & VV10 Verification
- Audited all PySCF `2.15.1` (`libxc 7.1.2`) functionals in `Challenge_04/scripts/diels_alder_cyclohexene_pyscf_audit.py` (`outputs/diels_alder_cyclohexene_pyscf_audit.json`):
  - `b3lyp` (LibXC 402, `nlc = ()`), `pbe0` (LibXC 406, `nlc = ()`), `wb97x` (LibXC 464, `nlc = ()`), `HYB_GGA_XC_WB97X_D` (LibXC 471, `nlc = ()`), `wb97x_v` (LibXC 466, `nlc = (((6.0, 0.01), 1),)`), `wb97m_v` (LibXC 531, `nlc = (((6.0, 0.01), 1),)`).
- **Bug Caught & Fixed:** An earlier pre-audit benchmark script paired `HYB_MGGA_XC_WB97M_V` with `simple-dftd3` without disabling PySCF's built-in VV10 non-local correlation. Those superseded benchmark files were deleted and replaced by the audited run with explicit `mf.nlc = ""` and `mf.do_nlc = lambda *a, **kw: False` (verified `E_nlc = 0.0` in raw output):
  - `ωB97M (no disp)/def2-TZVP`: $\Delta_r H^\circ = -153.42\text{ kJ/mol}$ ($+13.28\text{ kJ/mol}$).
  - **`ωB97M-D3(BJ)/def2-TZVP (VV10=OFF)`**: $\Delta E_\mathrm{D3} = -19.21\text{ kJ/mol}$, $\Delta_r H^\circ = -172.63\text{ kJ/mol}$ ($-5.93\text{ kJ/mol}$, $-3.56\%$; within $0.72\text{ kJ/mol}$ of `MACE-OFF23`'s $-173.35\text{ kJ/mol}$).
  - **`ωB97M-D3(BJ)/def2-QZVP (VV10=OFF)`**: $\Delta_r H^\circ = -170.87\text{ kJ/mol}$ ($-4.17\text{ kJ/mol}$, $-2.50\%$ vs. NIST $-166.70\text{ kJ/mol}$).
  - `ωB97M-V/def2-TZVP (VV10 ON, no D3)`: VV10 contributes $-25.11\text{ kJ/mol}$, giving $\Delta_r H^\circ = -178.52\text{ kJ/mol}$ ($-7.09\%$).
  - `ωB97X-D3(BJ)/def2-TZVP (XC=wb97x_v, VV10=OFF)`: $\Delta_r H^\circ = -193.58\text{ kJ/mol}$ ($-16.12\%$).
  - `ωB97X (2008)+D3(BJ)/def2-TZVP`: $\Delta_r H^\circ = -210.27\text{ kJ/mol}$ (reflecting $-22.68\text{ kJ/mol}$ double-counting relative to bare 2008 `ωB97X` $-187.60\text{ kJ/mol}$).

### Item 6 — Quantitative Separation of BSSE vs. Intrinsic BSIE
- The total `def2-SVP → def2-TZVP` reaction energy shift is $+30.46\text{ kJ/mol}$ (`ωB97X+D3`) and $+31.44\text{ kJ/mol}$ (`ωB97M-D3`).
- Adduct-geometry UKS triplet fragment Boys–Bernardi counterpoise calculations quantify:
  - `def2-SVP` fragment BSSE: $-12.27\text{ kJ/mol}$ (`C4H6` moiety $-5.52$, `C2H4` moiety $-6.74$).
  - `def2-TZVP` fragment BSSE: $-3.04\text{ kJ/mol}$ (`C4H6` moiety $-1.41$, `C2H4` moiety $-1.63$).
  - **BSSE reduction accounts for $+9.22\text{ kJ/mol}$ ($\approx 30\%$) of the SVP→TZVP shift; intrinsic BSIE accounts for $+21.24\text{ kJ/mol}$ ($\approx 70\%$).**
- `def2-TZVP → def2-QZVP` adds only $+1.68\text{ to }+1.76\text{ kJ/mol}$, confirming near-CBS convergence at `def2-TZVP`/`QZVP`.

### Item 7 — Local vs. Global Minima Distinction
- Documented explicitly in `Challenge_04/README.md`, `Challenge_05/README.md`, and `SCIENTIFIC_VALIDATION.md`:
  - Challenge 04a confirms `eq` as the lowest-energy **half-chair** conformer among the two sampled conformers (`eq`, `ax`), without claiming exhaustive global conformational search over boat/twist-boat states.
  - Challenge 05 explicitly identifies its spline minima as **constrained 1D minima** along the rigid-monomer slip-stacked coordinate ($\Delta x = 1.42\text{ \AA}$), distinct from the unconstrained 216-DOF global minimum.

### Item 8 — Verification of NIST Reference Values, Phases, Temperatures, Citations & DOIs
- **Critical Correction Made:** Verified via NIST Chemistry WebBook that **4-cyanocyclohexene (CAS 100-45-8)** has *no* evaluated gas-phase $\Delta_f H^\circ$ entry. All docs now attribute $+120.5 \pm 1.5\text{ kJ/mol}$ ($\Delta_r H^\circ = -170.10\text{ kJ/mol}$) strictly to the instructor's course README (`exercise_04/README.md`).
- **Cross-Checked ATcT vs. Course NIST Values (all gas phase, 298.15 K):**
  - Ethane combustion LHV: Course $-1428.70$ vs. ATcT $-1428.46\text{ kJ/mol}$ ($\Delta = 0.24\text{ kJ/mol}$).
  - Propene hydrogenation: Course $-125.11$ vs. ATcT $-125.08\text{ kJ/mol}$ ($\Delta = 0.03\text{ kJ/mol}$).
  - Cyclohexene Diels–Alder: NIST $-166.70$ vs. ATcT $-167.94\text{ kJ/mol}$ (noting acrylonitrile ATcT $+187.23$ vs. Pedley/NIST $+180.6\text{ kJ/mol}$).
- **Verified Literature DOIs:**
  - Sedlák et al., *J. Chem. Theory Comput.* 2013: `10.1021/ct400036b`
  - Al-Hamdani et al., *Nat. Commun.* 2021: `10.1038/s41467-021-24119-3`
  - Skinner et al., *J. Chem. Phys.* 2013: `10.1063/1.4790861`
  - Soper, *ISRN Phys. Chem.* 2013: `10.1155/2013/279463`
  - Holz, Heil & Sacco, *Phys. Chem. Chem. Phys.* 2000: `10.1039/B005319H`
  - Yeh & Hummer, *J. Phys. Chem. B* 2004: `10.1021/jp0477147`

### Items 9 & 10 — Liquid Water MD Audit & Supplemental Sampling Evaluation
- **Verified Correctness:** Exact COM pinning ($\le 1.97 \times 10^{-13}\text{ \AA}$), exact periodic unwrapping (`max_O_step <= 0.097 Å`), sound RDF normalization ($g_\mathrm{OO}(r \ge 4.2\text{ \AA}) = 1.000\text{–}1.041$), and trajectory independence (`run1` vs. `run4` frame-0 RMSD = $0.0598\text{ \AA}$ due to CUDA `float32` non-associativity).
- **Identified Protocol Limitations:** Residual $E_\mathrm{pot}$ equilibration drift ($-0.15\text{ to }-0.63\text{ eV}$), subdiffusive MSD exponents ($\alpha_\mathrm{MO} = 0.553\text{–}0.862 < 1$), strong Langevin friction ($\gamma = 0.01\text{ fs}^{-1}$), and experimental-viscosity approximation in Yeh–Hummer.
- **Supplemental Audit Run Preserving Original Runs:** All four official trajectories were preserved completely untouched. A supplemental 10 ps diagnostic run (`2.0 ps eq + 8.0 ps prod`, $\gamma = 0.001\text{ fs}^{-1}$, `seed = 999`, `outputs/water_md_audit_supplemental.json`) proved that starting from an un-minimized cubic lattice with weak friction leaves excess steric-clash heat un-drained ($T = 516.7\text{ K}$ after $2.0\text{ ps}$; $\langle T \rangle = 325.7\text{ K}$; $\Delta E_\mathrm{pot} = -1.31\text{ eV}$; $\alpha = 0.579$). Quantitative Fickian diffusion requires pre-MD geometry minimization, multi-ps thermalization, and $\ge 50\text{–}200\text{ ps}$ $NVE$ sampling in a larger ($\ge 64\text{–}128$ molecule) box.

### Items 11 & 12 — Mandatory/Optional Software Backends & Native Windows Alternatives
- Verified all official syllabus backends without installing WSL2 or modifying global system settings:
  - **Native Windows `PASS`:** `ASE 3.29.0`, `PyTorch 2.11.0+cu128` (`sm_120`), `mace-torch 0.3.17`, `torch-dftd 0.5.3`, `pymatgen 2026.10.24`, `MOPAC 23.2.5`, `xTB 6.7.1`, `xtb-python 22.1`, `PySCF 2.15.1` (`libcint 6.2.1`, `libxc 7.1.2`), `simple-dftd3 1.4.0`, `dftd4 4.2.0`, Intel MKL `NumPy 2.4.6`.
  - **Native Windows `BLOCKED`:**
    1. `NWChem` (no official `win-64` build or conda-forge package; third-party Cygwin builds are non-standard and unmaintained; exact all-electron `B3LYP/6-311++G**` executed natively via `PySCF 2.15.1`, and Linux/WSL2 scripts preserved).
    2. `Quantum ESPRESSO (pw.x)` (optional in Ex. 01; no `conda-forge win-64` build; not required by Challenges 02–06).
    3. `ALIGNN / DGL` (optional in Ex. 01; syllabus wheel index `https://data.dgl.ai/wheels/torch-2.5/cu126/repo.html` fails DNS resolution and PyPI `dgl 2.2.1` targets older PyTorch ABIs incompatible with `PyTorch 2.11.0+cu128` required for Blackwell `sm_120`; not required by Challenges 02–06).

### Items 13–16 — Reproducibility, Tone, Result Retention & Documentation Sync
- **Reproducibility & Portability:** Verified relative/portable paths in all scripts, zero credentials or hardcoded private tokens, excluded large `.model`/`.pt` weights via `.gitignore` with documented download instructions in `REPRODUCIBILITY.md`, and verified local Git integrity on `main`.
- **Neutral Scientific Tone & Complete Result Retention:** Removed promotional language across all READMEs and validation reports. Retained all scientifically valid poor-agreement outcomes transparently (`GFN2-xTB` $-52.23\%$ ethane combustion, $-50.74\%$ Diels–Alder; `MOPAC PM7` raw $\mathrm{H_2}$ $+19.80\text{ kJ/mol}$; `MACE-MP-0+D3` $-162.63\text{ kJ/mol}$ double-counting; `ωB97X+D3/def2-SVP` $-240.74\text{ kJ/mol}$; `Challenge 06` subdiffusive $\alpha < 1$ and supplemental heating diagnostic).
- **Synchronized Documentation:** All 6 challenge READMEs, root `README.md`, `SCIENTIFIC_VALIDATION.md`, `REPRODUCIBILITY.md`, `CHALLENGE_TRACKER.md`, `FINAL_SCIENTIFIC_AUDIT_REPORT.md`, the Turkish participant guide (`KATILIMCI_TURKCE_REHBER_2026.md`), and the draft submission email (`INSTRUCTOR_SUBMISSION_EMAIL_DRAFT.md`) are mutually consistent with raw numerical outputs.

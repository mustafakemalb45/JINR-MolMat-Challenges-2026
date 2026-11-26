# JINR BLTP Molecular & Materials Modeling School 2026 — Challenge Tracker

- **Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye — MSc Nuclear Applications)
- **School:** One-Day Hybrid School on Molecular and Materials Modeling (BLTP JINR, Dubna — 20 November 2026)
- **Instructors:** Miroslav Iliaš & Dipayan Sen
- **Official Repository:** `https://github.com/Schools-on-Molecular-Materials-Modeling/Molecular-and-Materials-Modeling-2026-November` (synced clean at commit `7e295b80ffc7ee097865093b302a4637fbea3387`)
- **Last Updated:** 2026-11-26 (Post-External Peer Review Corrections)

## Audit Status Legend

- `PASS` — All official requirements executed locally, converged, independently verified from raw outputs
- `PASS WITH LIMITATIONS` — All official tasks executed locally and verified, with explicitly documented methodological, reference, or sampling limitations
- `PARTIALLY COMPLETED — NWChem BLOCKED` — Official challenge explicitly requires `NWChem`, which is blocked on native Windows without WSL2; all native Windows backends passed, and Linux/WSL2 `NWChem` scripts plus an additional native `PySCF` benchmark are provided without claiming `NWChem` completion
- `FAIL` — Failed execution or unresolved scientific error *(none remaining)*
- `BLOCKED` — Specific software backend blocked by verified native Windows platform/dependency constraint

---

## Challenge-Level Classification Summary

| Challenge | Overall Classification | Primary Reason for Classification |
| :--- | :---: | :--- |
| **Challenge 01** | `PARTIALLY COMPLETED — NWChem BLOCKED` | Native GPU/MLIP (`MACE`, `torch-dftd`) & native QM (`MOPAC`, `xTB`, additional `PySCF`) all `PASS`; mandatory `NWChem` check (plus optional `Quantum ESPRESSO` and `ALIGNN/DGL`) is `BLOCKED` on native `win-64` without WSL2. |
| **Challenge 02** | `PARTIALLY COMPLETED — NWChem BLOCKED` | `MACE-MP-0+D3`, `MOPAC PM7`, `GFN2-xTB`, and additional `PySCF B3LYP/6-311++G**` all `PASS` (`16/16` Eckart-projected `n_imag=0`); mandatory `NWChem` is `BLOCKED` natively on `win-64` (`PySCF` is an additional alternative, not evidence of `NWChem` execution). |
| **Challenge 03** | `PASS` | All 3 required methods (`MACE-OFF23`, `MOPAC PM7`, `GFN2-xTB`) converged (`9/9` Eckart-projected `n_imag=0`), propene `C3H6_Cs` isomer verified, validated against NIST/ATcT. |
| **Challenge 04** | `PASS WITH LIMITATIONS` | All 04a & 04b calculations converged (`15/15` Eckart-projected `n_imag=0`), including clean `VV10=OFF` `ωB97M-D3(BJ)/def2-QZVP` (`-170.87 kJ/mol`) and diagnostic ghost-basis study; limitations: 4-cyanocyclohexene lacks a NIST WebBook gas-phase $\Delta_f H^\circ$ entry (course ref used) and only `eq`/`ax` half-chair conformers were sampled. |
| **Challenge 05** | `PASS WITH LIMITATIONS` | All 6 methods $\times$ 47 fine $z$-points converged and verified; limitation: constrained 1D rigid-monomer slip-stacked scan ($\Delta x = 1.42\text{ \AA}$) rather than unconstrained 216-DOF global optimization, and dispersion/long-range interpretations are qualitative without explicit EDA. |
| **Challenge 06** | `PASS WITH LIMITATIONS` | All 4 instructor runs + 1 supplemental 10 ps audit run executed cleanly with synchronized dual coordination numbers (`n_coord_OO_r330A` and `n_coord_OO_rmin1`); limitations: instructor's 0.50 ps equilibration leaves $-0.15\text{ to }-0.63\text{ eV}$ $E_\mathrm{pot}$ drift, 2–4 ps runs remain subdiffusive ($\alpha_\mathrm{MO}=0.55\text{–}0.86$), strong Langevin friction ($\gamma=0.01\text{ fs}^{-1}$), and approximate experimental-viscosity Yeh–Hummer shift. |

---

## Task-by-Task Implementation & Validation Matrix

| Challenge | Official Requirement | Backend / Method | Status | Reference Benchmark | Computed Result | Deviation | Notes |
| :--- | :--- | :--- | :---: | :--- | :--- | :--- | :--- |
| **Challenge 01** | Core Python / ASE / Blackwell GPU `sm_120` check | `molmatmodel` (`PyTorch 2.11+cu128`, MKL `NumPy 2.4.6`) | `PASS` | Finite E/F, GPU=CPU | FP64 matmul diff `0.00`, autograd `3.64e-12` | Machine precision | EMT/LJ/Morse all `PASS` |
| **Challenge 01** | MACE-OFF23 (med) & MACE-MP-0 (med+D3) on $\mathrm{H_2O}$ | `MACE 0.3.17` + `torch-dftd 0.5.3` (CUDA) | `PASS` | Finite E/F, GPU=CPU | `-2081.1164 eV` / `-14.1691 eV` | $\|\Delta E\|=0.00$, $\|\Delta F\|\le 3.9\times 10^{-15}$ | Verified on RTX 5090 `sm_120` |
| **Challenge 01** | MOPAC PM7 $\mathrm{H_2O}$ ASE + pure `.mop` check | `MOPAC 23.2.5` (`qm_backends`, `win-64`) | `PASS` | $\Delta_f H^\circ(\mathrm{H_2O})\approx -241.8\text{ kJ/mol}$ | `-241.40 kJ/mol` (G2 geom), CLI rc=0 | `-0.43 kJ/mol` (relaxes to `-241.83`) | Native Windows binary |
| **Challenge 01** | GFN2-xTB & additional PySCF B3LYP/6-31G* + D3(BJ) | `xTB 6.7.1`, `PySCF 2.15.1`, `simple-dftd3 1.4.0` | `PASS` | Finite E/F, SCF conv. | xTB `-137.9678 eV`; PySCF `-76.407024 Ha` | SCF converged | Native Windows (`PySCF` is additional) |
| **Challenge 01** | **Required:** NWChem B3LYP/6-31G* $\mathrm{H_2O}$ check | NWChem (Linux/MPI only) | `BLOCKED` | — | — | — | No `win-64` build; WSL2 prohibited; Linux script in `Challenge_01/scripts/check_nwchem_linux_ref.py` |
| **Challenge 01** | Optional Quantum ESPRESSO (`pw.x`) check | Quantum ESPRESSO (Linux/MPI) | `BLOCKED` | — | — | — | Optional in Ex. 01; no `conda-forge win-64` build |
| **Challenge 01** | Optional ALIGNN / DGL installation | `dgl` / `alignn` | `BLOCKED` | — | — | — | Optional in Ex. 01; `data.dgl.ai` DNS fails & PyPI `dgl 2.2.1` incompatible with `PyTorch 2.11+cu128` (`sm_120`) |
| **Challenge 02** | Ethane combustion: $\mathrm{C_2H_6 + 3.5\,O_2 \to 2\,CO_2 + 3\,H_2O}$ | `MACE-MP-0 (med + D3)` (CUDA) | `PASS` | $-1428.70\text{ kJ/mol}$ (Course/NIST LHV; ATcT $-1428.46$) | `-1289.80 kJ/mol` (`-13.3679 eV`) | `+138.90 kJ/mol` (`+9.72%`) | `4/4` Eckart `n_imag=0`; PBE $\mathrm{O_2}$ error |
| **Challenge 02** | Ethane combustion (298.15 K) | `MOPAC PM7` (`TRIPLET UHF` for $\mathrm{O_2}$) | `PASS` | $-1428.70\text{ kJ/mol}$ | `-1356.59` (ref $\mathrm{O_2}$) / `-1222.28` (raw) | `+72.11 kJ/mol` (`+5.05%`) | `4/4` Eckart `n_imag=0`; both conventions retained |
| **Challenge 02** | Ethane combustion (298.15 K) | `GFN2-xTB` (triplet `initial_magmoms=[1,1]`) | `PASS` | $-1428.70\text{ kJ/mol}$ | `-2174.86 kJ/mol` (`-22.5408 eV`) | `-746.16 kJ/mol` (`-52.23%`) | `4/4` `xtb 6.7.1 CLI` Eckart `n_imag=0`; tight-binding bias |
| **Challenge 02** | Ethane combustion (additional native DFT benchmark) | `PySCF B3LYP / 6-311++G**` (RKS/UKS) | `PASS` | $-1428.70\text{ kJ/mol}$ | `-1349.63 kJ/mol` (`-13.9879 eV`) | `+79.07 kJ/mol` (`+5.53%`) | `4/4` analytical Eckart `n_imag=0`; $\mathrm{O_2}\ \langle S^2\rangle=2.0088$; alternative to NWChem |
| **Challenge 02** | **Required:** Ethane combustion via NWChem | `NWChem B3LYP / 6-311++G**` | `BLOCKED` | $-1428.70\text{ kJ/mol}$ | — | — | Linux/WSL2 script preserved; `PySCF` is not NWChem execution |
| **Challenge 03** | Propene hydrogenation: $\mathrm{C_3H_6 + H_2 \to C_3H_8}$ | `MACE-OFF23 (medium)` (CUDA) | `PASS` | $-125.11\text{ kJ/mol}$ (Course/NIST; ATcT $-125.08$) | `-118.96 kJ/mol` (`-1.2329 eV`) | `+6.15 kJ/mol` (`+4.92%`) | `C3H6_Cs` verified; `3/3` Eckart `n_imag=0` |
| **Challenge 03** | Propene hydrogenation (298.15 K) | `MOPAC PM7` (ref & raw $\mathrm{H_2}$) | `PASS` | $-125.11\text{ kJ/mol}$ | `-114.13` (ref $\mathrm{H_2}$) / `+19.80` (raw) | `+10.98 kJ/mol` (`+8.77%`) | `3/3` Eckart `n_imag=0`; NDDO $\mathrm{H_2}$ artifact |
| **Challenge 03** | Propene hydrogenation (298.15 K) | `GFN2-xTB` | `PASS` | $-125.11\text{ kJ/mol}$ | `-164.44 kJ/mol` (`-1.7043 eV`) | `-39.33 kJ/mol` (`-31.44%`) | `3/3` `xtb 6.7.1 CLI` Eckart `n_imag=0` |
| **Challenge 04a** | Diels–Alder: $\mathrm{C_4H_6 + C_3H_3N \to C_7H_9N}$ (`eq` & `ax`) | `MACE-OFF23 (medium)` (CUDA) | `PASS WITH LIMITATIONS` | $-170.10\text{ kJ/mol}$ *(course README; not in NIST)* | `-175.36` (`eq`) / `-174.87` (Boltz.) | `-5.26` (`-3.09%`) / `-4.77` (`-2.80%`) | `eq` lower half-chair; `4/4` Eckart `n_imag=0` |
| **Challenge 04a** | Diels–Alder: 1,3-butadiene + acrylonitrile | `MOPAC PM7` | `PASS WITH LIMITATIONS` | $-170.10\text{ kJ/mol}$ *(course README)* | `-181.58 kJ/mol` (`eq`, $\Delta H_\mathrm{ax-eq}=+2.39$) | `-11.48 kJ/mol` (`-6.75%`) | `4/4` Eckart `n_imag=0` |
| **Challenge 04a** | Diels–Alder: 1,3-butadiene + acrylonitrile | `GFN2-xTB` | `PASS WITH LIMITATIONS` | $-170.10\text{ kJ/mol}$ *(course README)* | `-256.42` (`eq`) / `-256.12` (Boltz.) | `-86.32 kJ/mol` (`-50.74%`) | `4/4` `xtb 6.7.1 CLI` Eckart `n_imag=0` |
| **Challenge 04b** | Parent Diels–Alder ($\mathrm{C_4H_6 + C_2H_4 \to C_6H_{10}}$) via **PySCF** | `PySCF 2.15.1` opt+freq (`def2-SVP`) + audited `TZVP/QZVP` | `PASS` | $-166.70\text{ kJ/mol}$ (NIST) | **`-170.87`** (`ωB97M-D3(BJ)/QZVP`, VV10=OFF), **`-172.63`** (`TZVP`), `-178.52` (`ωB97M-V/TZVP`), `-149.10` (`B3LYP-D3/TZVP`), `-240.74` (`ωB97X+D3/SVP`) | **`-4.17 kJ/mol` (`-2.50%`)** at `QZVP` | `3/3` analytical Eckart `n_imag=0`; VV10=OFF verified; diagnostic ghost-basis test documented |
| **Challenge 02–04** | Cross-challenge Eckart-projected Hessian revalidation | `hessian_eckart.py` + `revalidate_hessians_eckart.py` | `PASS` | `n_imag_internal == 0` without index slicing | **40/40 species: `n_imag_all = 0`, `n_imag_gen = 0`** | `0` imaginary internal modes | Preserves raw $3N$, rigid-body & projected internal spectra (`eckart_hessian_revalidation_all40.json`) |
| **Challenge 05** | Coronene dimer ($\mathrm{C_{48}H_{24}}$) 47-point fine $z$-scan | `MACE-OFF23`, `MACE-MP-0` (bare & +D3) | `PASS WITH LIMITATIONS` | $z_\mathrm{eq}\approx 3.38\text{ \AA}$, $-81.6\text{ to }-85.8\text{ kJ/mol}$ (CCSD(T)/FN-DMC) | OFF23: `-56.30` (`3.557 Å`); MP0 bare: `-71.57` (`3.689 Å`); MP0+D3: `-162.63` (`3.452 Å`) | Cutoff & overbinding quantified | Constrained 1D rigid-monomer scan ($\Delta x=1.42\text{ \AA}$) |
| **Challenge 05** | Coronene dimer 47-point fine $z$-scan | `MOPAC PM7` & `PM6-D3H4` | `PASS WITH LIMITATIONS` | CCSD(T)/CBS & FN-DMC | **PM6-D3H4: `-70.56` (`3.444 Å`)**; PM7: `-118.38` (`3.482 Å`) | `+11.44 kJ/mol` (`+14.0%`, PM6-D3H4) | Constrained 1D rigid-monomer scan |
| **Challenge 05** | Coronene dimer 47-point fine $z$-scan | `GFN2-xTB` (analytical D4) | `PASS WITH LIMITATIONS` | CCSD(T)/CBS & FN-DMC | `-98.19 kJ/mol` (`3.179 Å`) | `-16.19 kJ/mol` (`-19.7%`) | Positive long-range feature ($6\text{–}10\text{ \AA}$) discussed qualitatively |
| **Challenge 06** | Liquid water NVT MD (32 $\mathrm{H_2O}$, 300 K): **3× 4,000 steps** | `MACE-OFF23 (small, float32, CUDA)` | `PASS WITH LIMITATIONS` | $r_1=2.80\text{ \AA}$, $g_1=2.57\text{–}2.80$, $n_{3.30}=4.3\text{–}4.7$, $D=2.30$ | $r_1=2.82\pm 0.04\text{ \AA}$, $g_1=2.50\pm 0.26$, $n_{3.30}=4.453\pm 0.090$, $n_{r_{\min,1}}=6.467\pm 1.244$, $D_\mathrm{MO}=1.74\pm 0.41$ ($2.48\pm 0.41$ w/ YH est.) | $+0.02\text{ \AA}$ ($r_1$) | Seeds `42, 137, 2026`; residual $E_\mathrm{pot}$ drift & $\alpha_\mathrm{MO}=0.61\text{–}0.86$ |
| **Challenge 06** | Liquid water NVT MD: **extended 8,000 steps (4.00 ps)** | `MACE-OFF23 (small, float32, CUDA)` | `PASS WITH LIMITATIONS` | Same experimental benchmarks | $r_1=2.82\text{ \AA}$, $g_1=2.70$, $n_{3.30}=4.570$, $n_{r_{\min,1}}=6.182$, $D_\mathrm{MO}=1.03$ ($1.77$ w/ YH est.) | $+0.02\text{ \AA}$, $g_1$ & $n_{3.30}$ in range | Diverged from `run1` (`0.0598 Å` f0 RMSD); $\alpha_\mathrm{MO}=0.553$ |
| **Challenge 06** | Supplemental MD audit: **2.0 ps eq + 8.0 ps prod ($\gamma=0.001$)** | `MACE-OFF23 (small, float32, CUDA)` | `PASS` *(diagnostic)* | Equilibration & friction sensitivity test | $\langle T\rangle=325.7\pm 61.3\text{ K}$, $\Delta E_\mathrm{pot}=-1.31\text{ eV}$, $r_1=2.82\text{ \AA}$, $g_1=2.54$, $D_\mathrm{MO}=1.56$ ($\alpha=0.579$) | Diagnostic only | Proves pre-MD minimization is required before weak-friction MD |

# JINR BLTP Molecular & Materials Modeling School 2026 — Challenge Tracker

- **Participant:** Mustafa Kemal Ballıöz (Ege University, Institute of Nuclear Sciences, Türkiye — MSc Nuclear Applications)
- **School:** One-Day Hybrid School on Molecular and Materials Modeling (BLTP JINR, 20 November 2026)
- **Instructors:** Miroslav Iliaš & Dipayan Sen
- **Official Repository:** `https://github.com/Schools-on-Molecular-Materials-Modeling/Molecular-and-Materials-Modeling-2026-November` (synced commit `7e295b8`)
- **Last Updated:** 2026-11-26 (All native Windows calculations completed and validated)

## Status Legend

- `PASS` — Executed locally, converged, validated against reference, outputs & logs preserved
- `BLOCKED` — Blocked by verified native Windows platform constraint (diagnosed and documented with Linux/WSL2 scripts)
- `FAIL` / `IN PROGRESS` / `NOT STARTED` — None remaining

---

## Master Challenge Implementation & Validation Matrix

| Challenge | Official Requirement | Backend / Method | Status | Reference Benchmark | Computed Result | Deviation | Notes |
| :--- | :--- | :--- | :---: | :--- | :--- | :--- | :--- |
| **Challenge 01** | Core Python / ASE / Blackwell GPU `sm_120` verification | `molmatmodel` (`PyTorch 2.11+cu128`, MKL `NumPy 2.4.6`) | `PASS` | Finite E/F, GPU=CPU | FP64 matmul diff `0.00`, autograd `3.64e-12` | Machine precision | EMT/LJ/Morse all `PASS` |
| **Challenge 01** | MACE-OFF23 (med) & MACE-MP-0 (med+D3) on $\mathrm{H_2O}$ | `MACE 0.3.17` + `torch-dftd 0.5.3` (CUDA) | `PASS` | Finite E/F, GPU=CPU | `E=-2081.1164 eV` / `-14.1691 eV` | $\|\Delta E\|=0.00$, $\|\Delta F\|\le 3.9\times 10^{-15}$ | Verified on RTX 5090 |
| **Challenge 01** | MOPAC PM7 $\mathrm{H_2O}$ ASE + pure `.mop` check | `MOPAC 23.2.5` (`qm_backends`, `win-64`) | `PASS` | $\Delta_f H^\circ(\mathrm{H_2O})\approx -241.8\text{ kJ/mol}$ | `-241.40 kJ/mol` (unrelaxed G2), CLI rc=0 | `-0.43 kJ/mol` (relaxes to `-241.83`) | Native Windows binary |
| **Challenge 01** | GFN2-xTB & PySCF B3LYP/6-31G* + D3(BJ) on $\mathrm{H_2O}$ | `xTB 6.7.1`, `PySCF 2.15.1`, `simple-dftd3 1.4.0` | `PASS` | Finite E/F, SCF conv. | xTB `-137.9678 eV`; PySCF `-76.407024 Ha` | Exact convergence | Native Windows |
| **Challenge 01** | NWChem B3LYP/6-31G* $\mathrm{H_2O}$ check | NWChem (Linux/MPI only) | `BLOCKED` | — | — | — | No `win-64` build; WSL2 prohibited; script in `scripts/check_nwchem_linux_ref.py` |
| **Challenge 02** | Ethane combustion: $\mathrm{C_2H_6 + 3.5 O_2 \to 2 CO_2 + 3 H_2O}$ | `MACE-MP-0 (med + D3)` (CUDA) | `PASS` | $-1428.70\text{ kJ/mol}$ (NIST LHV) | `-1289.80 kJ/mol` (`-13.3679 eV`) | `+138.90 kJ/mol` (`+9.72%`) | All $n_\mathrm{imag}=0$; PBE $\mathrm{O_2}$ error |
| **Challenge 02** | Ethane combustion (298.15 K) | `MOPAC PM7` (`TRIPLET UHF` for $\mathrm{O_2}$) | `PASS` | $-1428.70\text{ kJ/mol}$ | `-1356.59` (ref $\mathrm{O_2}$) / `-1222.28` (raw) | `+72.11 kJ/mol` (`+5.05%`) | All $n_\mathrm{imag}=0$ |
| **Challenge 02** | Ethane combustion (298.15 K) | `GFN2-xTB` (`uhf=2` for $\mathrm{O_2}$) | `PASS` | $-1428.70\text{ kJ/mol}$ | `-2174.86 kJ/mol` (`-22.5408 eV`) | `-746.16 kJ/mol` (`-52.23%`) | Matches methane `-52.4%` bias |
| **Challenge 02** | Ethane combustion (298.15 K) | `PySCF B3LYP / 6-311++G**` (RKS/UKS) | `PASS` | $-1428.70\text{ kJ/mol}$ | `-1349.63 kJ/mol` (`-13.9879 eV`) | `+79.07 kJ/mol` (`+5.53%`) | $\mathrm{O_2}\ \langle S^2\rangle=2.0088$; bonds $\le 0.004\text{ \AA}$ |
| **Challenge 02** | Ethane combustion (298.15 K) | `NWChem B3LYP / 6-311++G**` | `BLOCKED` | $-1428.70\text{ kJ/mol}$ | — | — | Linux/WSL2 script preserved; same theory run via PySCF |
| **Challenge 03** | Propene hydrogenation: $\mathrm{C_3H_6 + H_2 \to C_3H_8}$ | `MACE-OFF23 (medium)` (CUDA) | `PASS` | $-125.11\text{ kJ/mol}$ (NIST) | `-118.96 kJ/mol` (`-1.2329 eV`) | `+6.15 kJ/mol` (`+4.92%`) | `C3H6_Cs` verified; all $n_\mathrm{imag}=0$ |
| **Challenge 03** | Propene hydrogenation (298.15 K) | `MOPAC PM7` (ref & raw $\mathrm{H_2}$) | `PASS` | $-125.11\text{ kJ/mol}$ | `-114.13` (ref $\mathrm{H_2}$) / `+19.80` (raw) | `+10.98 kJ/mol` (`+8.77%`) | Documents NDDO $\mathrm{H_2}$ artifact |
| **Challenge 03** | Propene hydrogenation (298.15 K) | `GFN2-xTB` | `PASS` | $-125.11\text{ kJ/mol}$ | `-164.44 kJ/mol` (`-1.7043 eV`) | `-39.33 kJ/mol` (`-31.44%`) | Minimal-basis $\pi \to \sigma$ overbinding |
| **Challenge 04a** | Diels–Alder: $\mathrm{C_4H_6 + C_3H_3N \to C_7H_9N}$ (`eq` & `ax`) | `MACE-OFF23 (medium)` (CUDA) | `PASS` | $-170.10\text{ kJ/mol}$ (NIST/Pedley) | `-175.36` (`eq`) / `-174.87` (Boltz.) | `-5.26` (`-3.09%`) / `-4.77` (`-2.80%`) | `eq` global min; all $n_\mathrm{imag}=0$ |
| **Challenge 04a** | Diels–Alder: 1,3-butadiene + acrylonitrile | `MOPAC PM7` | `PASS` | $-170.10\text{ kJ/mol}$ | `-181.58 kJ/mol` (`eq`, $\Delta H_\mathrm{ax-eq}=+2.39$) | `-11.48 kJ/mol` (`-6.75%`) | All $n_\mathrm{imag}=0$ |
| **Challenge 04a** | Diels–Alder: 1,3-butadiene + acrylonitrile | `GFN2-xTB` | `PASS` | $-170.10\text{ kJ/mol}$ | `-256.42` (`eq`) / `-256.12` (Boltz.) | `-86.32 kJ/mol` (`-50.74%`) | All $n_\mathrm{imag}=0$ |
| **Challenge 04b** | Parent Diels–Alder ($\mathrm{C_4H_6 + C_2H_4 \to C_6H_{10}}$) via **PySCF** | `PySCF` (`ωB97X-D3/def2-SVP` opt+freq + `def2-TZVP` benchmark) | `PASS` | $-166.70\text{ kJ/mol}$ (NIST) | **`-178.52`** (`ωB97M-V/TZVP`), `-149.10` (`B3LYP-D3/TZVP`), `-210.25` (`ωB97X-D3/TZVP`), `-240.74` (`SVP`) | **`-11.82 kJ/mol` (`-7.09%`)** at `ωB97M-V/TZVP` | All $n_\mathrm{imag}=0$; BSSE (`+30.5 kJ/mol`) & D3 double-counting diagnosed |
| **Challenge 05** | Coronene dimer ($\mathrm{C_{48}H_{24}}$) 47-point fine $z$-scan | `MACE-OFF23`, `MACE-MP-0` (bare & +D3) | `PASS` | $z_\mathrm{eq}\approx 3.38\text{ \AA}$, $-81.6\text{ to }-85.8\text{ kJ/mol}$ | OFF23: `-56.30` (`3.557 Å`); MP0 bare: `-71.57` (`3.689 Å`); MP0+D3: `-162.63` (`3.452 Å`) | Cutoff & D3 double-counting diagnosed | 47 points + cubic spline |
| **Challenge 05** | Coronene dimer 47-point fine $z$-scan | `MOPAC PM7` & `PM6-D3H4` | `PASS` | CCSD(T)/CBS & FN-DMC | **PM6-D3H4: `-70.56` (`3.444 Å`)**; PM7: `-118.38` (`3.482 Å`) | **`+11.44 kJ/mol` (`+14.0%`)** (PM6-D3H4 winner) | Full 47-point CSVs & trajectories |
| **Challenge 05** | Coronene dimer 47-point fine $z$-scan | `GFN2-xTB` (analytical D4) | `PASS` | CCSD(T)/CBS & FN-DMC | `-98.19 kJ/mol` (`3.179 Å`) | `-16.19 kJ/mol` (`-19.7%`) | Quadrupole hump at $6\text{–}10\text{ \AA}$ diagnosed |
| **Challenge 06** | Liquid water NVT MD (32 $\mathrm{H_2O}$, 300 K): **3× 4,000 steps** | `MACE-OFF23 (small, float32, CUDA)` | `PASS` | $r_1=2.80\text{ \AA}$, $g_1=2.57\text{–}2.80$, $D=2.30$ | $r_1=2.82\pm 0.04\text{ \AA}$, $g_1=2.50\pm 0.26$, $n_\mathrm{OO}=4.45\pm 0.09$, $D_\mathrm{MO}+\Delta D_\mathrm{YH}=2.48\pm 0.41$ | $+0.02\text{ \AA}$, $+7.8\%$ on $D_\infty$ | Seeds `42, 137, 2026`; $\langle T\rangle=299.2\text{ K}$ |
| **Challenge 06** | Liquid water NVT MD: **extended 8,000 steps (4.00 ps)** | `MACE-OFF23 (small, float32, CUDA)` | `PASS` | Same experimental benchmarks | $r_1=2.82\text{ \AA}$, **$g_1=2.70$**, **$n_\mathrm{OO}=4.57$**, $D_\mathrm{MO}=1.03$ ($D_\infty=1.77$) | $+0.02\text{ \AA}$, exact $g_1$ & $n_\mathrm{OO}$ | $\langle T\rangle=296.9\pm 24.0\text{ K}$ |

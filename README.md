# Superheavy-Gold Relativistic Plane-Wave Benchmark (`CnAu` @ 240 Ry)

Fully relativistic, noncollinear spin-orbit PBE plane-wave benchmark (`Quantum ESPRESSO v.7.6`, 4 MPI ranks, `ecutwfc = 240 Ry`, `ecutrho = 960 Ry`, 12 A cubic cell) for Copernicium (`Cn`, Z = 112), Gold (`Au`, Z = 79), and the `CnAu` dimer (2.75 A).

Every reported number and PNG figure is parsed reproducibly from the raw `.out` logs in `raw_qe_240ry/`:

    python3 scripts/analyze_cnau_240.py
    python3 scripts/generate_extra_figures.py

## Convergence & Results Summary

| Calculation | Status | Total Energy (Ry) | SCF Accuracy (Ry) | Magnetization (uB) |
| :--- | :--- | ---: | :--- | :--- |
| `au_240` | Converged (`!`, 10 iters) | `-295.17332817` | `< 7e-8` | M_tot = 1.00, M_abs = 1.06 |
| `cn_240` | Converged (`!`, 1 iter) | `-3335.87898175` | `< 6e-8` | closed-shell (0.00) |
| `cnau_240` (2.75 A) | Interrupted in iter 99 (plateau) | `-3631.09904112` (min, iter 46) to iter 98 | `< 3.87e-06` (best, iter 92) | M_tot = 0.90, M_abs = 1.39 |

* **Monomer sum:** `-3631.05230992 Ry`
* **Diagnostic `CnAu` binding energy (2.75 A, 240 Ry):** **`-61.35` to `-60.60` kJ/mol** (`-60.76` kJ/mol at tightest SCF accuracy, iter 92). Note: this is a 2-atom vacuum dimer benchmark, not a direct periodic Au(111) surface adsorption energy.
* **SCF stall diagnosis:** Default `plain` mixing (`mixing_beta = 0.30`) in a large 12 A vacuum box causes long-wavelength spin-density sloshing (`M_tot` locks at `0.90 uB` while `M_abs` drifts upward). Future reruns should use `mixing_mode = 'local-TF'`, `mixing_beta = 0.15`, `conv_thr = 1.0d-6`.
* **Relativistic atomic spectrum (`cn_240.out`, Fermi level `-3.5231 eV`):** captures `7s1/2-6d5/2` orbital inversion (**2.59 eV**), `6d` SO splitting (**3.16 eV**), `6p` SO splitting (**44.14 eV**), `5p` SO splitting (**214.58 eV**), and a **4.21 eV** closed-shell HOMO-LUMO gap (`6d5/2 -> 7p1/2`).

## Figures

### Au vs Cn Relativistic Comparison

![Au vs Cn Relativistic Comparison](figures/au_vs_cn_relativity.png)

### Copernicium Frontier Relativistic Levels

![Copernicium Frontier Relativistic Levels](figures/cn_relativistic_levels.png)

### Copernicium Full Orbital Spectrum (6p straddling 5f)

![Copernicium Full Orbital Spectrum (6p straddling 5f)](figures/cn_full_spectrum.png)

### CnAu 240 Ry SCF Plateau & Spin-Sloshing Diagnostics

![CnAu 240 Ry SCF Plateau & Spin-Sloshing Diagnostics](figures/cnau_240_scf_diagnostics.png)

### CnAu Full SCF History & 12 A Periodic Cell

![CnAu Full SCF History & 12 A Periodic Cell](figures/cnau_full_trace_and_geometry.png)

### Au 10-Step Convergence & QE Wall-Time Breakdown

![Au 10-Step Convergence & QE Wall-Time Breakdown](figures/au_240_and_timing.png)

## Pseudopotential Provenance (MD5 from QE Logs)

* `Au_nc-fr-04_pbe_standard.upf`: `0f4c7ff4841ea3d6668dbbe9cc620d4d`
* `Cn_tantardini__112_Cn__Cn_5spdf_r_fixed.upf`: `51c6e53ee201c24464152705e9edc11d` (XML `<*>` tag patch only)

## Scope Note

This repository contains only the 240 Ry FR-SO `Cn`/`Au`/`CnAu` benchmark logs and scripts. Stale `au111_clean.*` crash logs from an earlier Ubuntu `QE 6.7MaX` environment and the isolated 240 Ry 2-atom `mace_dft_frames.extxyz` file (cutoff-incompatible with 90 Ry Au(111) slab training sets) are intentionally excluded.

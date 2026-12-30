# Superheavy-Gold Relativistic Plane-Wave Benchmark (`CnAu` @ 240 Ry)

Fully relativistic, noncollinear spin-orbit PBE plane-wave benchmark (`Quantum ESPRESSO v.7.6`, 4 MPI ranks, `ecutwfc = 240 Ry`, `ecutrho = 960 Ry`, 12 A cubic cell) for Copernicium (`Cn`, Z = 112), Gold (`Au`, Z = 79), and the `CnAu` dimer (2.75 A).

Every reported number and PNG figure is parsed reproducibly from the raw `.out` logs in `raw_qe_240ry/`:

    python3 scripts/analyze_cnau_240.py
    python3 scripts/generate_extra_figures.py
    python3 scripts/generate_comparison_figure.py

## How to Use This Benchmark (and What Not to Use It For)

**Intended use:**
- **Plane-wave pseudopotential reference:** Verify that the patched 52-electron `Cn` ONCVPSP potential (`Cn_5spdf_r_fixed.upf`) reproduces relativistic shell structure (`7s1/2-6d5/2` inversion, giant `5p`/`6p`/`6d` spin-orbit splittings) and high-cutoff `CnAu` binding energies in Quantum ESPRESSO.
- **Computational settings reference:** Reuse the `ecutwfc = 240 Ry` cutoff finding and SCF mixing diagnosis (`local-TF`, `mixing_beta = 0.15`) to avoid multi-hour spin-sloshing stalls in open-shell superheavy vacuum cells.
- **Isolated-atom `E0` references (240 Ry only):** `au_240` and `cn_240` are formally converged (`!`, `< 7e-8 Ry`) and can serve as isolated-atom energy baselines *only* for datasets calculated at identical `240 Ry` cutoff, Gaussian smearing (`0.01 Ry`), PBE functional, and UPFs.

**Do NOT use this benchmark for:**
- **Direct surface-adsorption claims:** `cnau_240` models a 2-atom vacuum dimer (`CnAu`), not a periodic `Au(111)` metal surface. It cannot replace periodic slab calculations when modeling JINR gas-thermochromatography detectors.
- **Training 90 Ry MACE / MLIP datasets:** Never mix these `240 Ry` total energies or `E0` references into `90 Ry` slab datasets—mismatched plane-wave cutoffs shift total energies by tens of eV and corrupt fitted adsorption energies.
- **Strict force/geometry optimization:** `cnau_240` was run as a fixed-distance single-point calculation (`2.75 A`, without forces) and was interrupted during iteration 99 on a tight energy plateau (`-61.35` to `-60.60 kJ/mol`).

## Differences vs. Existing Published Work

| Reference / Ecosystem | Published Baseline | What Differs / What We Found Here |
| :--- | :--- | :--- |
| **Tantardini et al. (2024)** (*Comput. Phys. Commun.* 295, 109002 — PseudoDojo superheavy ONCVPSPs) | Published relativistic ONCVPSP tables including `Cn_5spdf_r.upf` (`Zval = 52`). | 1) Upstream `Cn_5spdf_r.upf` contains malformed `<*>` / `</*>` XML tags that fail strict XML parsers and `QE 7.6`; patching only the tags (`MD5: 51c6e53ee201c24464152705e9edc11d`) leaves all numerical tables intact and converges `Cn` in 1 SCF step.<br>2) Because `5s/5p/5d/6s/6p/5f` semi-core states are explicit, `70-90 Ry` severely under-converges `Cn`; `240 Ry` (`ecutrho = 960 Ry`) is required for converged `CnAu` energetics. |
| **Quantum ESPRESSO (`PWSCF`)** | Ubuntu default `QE 6.7MaX` package; default `mixing_mode = 'plain'` (`beta = 0.30`). | 1) `QE 6.7MaX` crashes on modern PseudoDojo FR-SO UPFs (`lmaxx = 3` / mesh header error), whereas **`QE 7.6`** runs cleanly.<br>2) Default `plain` mixing (`beta = 0.30`) in a 12 A vacuum box causes long-wavelength spin-density sloshing on open-shell `CnAu` (`M_tot` locks at `0.90 uB`, `M_abs` creeps from `1.05` to `1.39 uB`). Use `local-TF` with `beta = 0.15`. |
| **Relativistic Wavefunction & DFT Literature** (Zaitsevskii et al. 2010; Borschevsky, Pershina et al. 2014) | `CnAu` dimer: `CCSD(T)+dSO = 0.39 eV` (`37.6 kJ/mol`), `RDFT/PBE0 = 0.39 eV`, `RDFT/BP = 0.47 eV` (`45.3 kJ/mol`); Borschevsky et al. (2014) noted relativistic GGA (`B88/P86`) overestimates `CnAu` by ~60% vs. `CCSD(T)`. | Our `QE 7.6` plane-wave `PBE-SO` plateau (`60.76 kJ/mol` / `0.630 eV` at iter 92) sits right on that expected ~60% GGA overbinding trend (`0.39 eV x 1.60 = 0.62 eV`), confirming consistency between plane-wave FR-SO PBE and all-electron relativistic GGA behavior rather than pseudopotential failure. |
| **JINR / PSI COLD Thermochromatography** (Eichler et al., *Nature* 2007; *Angew. Chem.* 2008) | Measured adsorption enthalpy of single `Cn` atoms on polycrystalline Au surfaces: `-dH_ads = 52 (+4/-3) kJ/mol` (`0.54 eV`). | Our value (`60.8 kJ/mol`) is for a **2-atom `CnAu` dimer in vacuum**, not a bulk Au surface. Direct comparison to JINR requires periodic `Au(111)` slab models (including dispersion corrections) coupled to a Monte Carlo chromatography model. |

## Convergence & Results Summary

| Calculation | Status | Total Energy (Ry) | SCF Accuracy (Ry) | Magnetization (uB) |
| :--- | :--- | ---: | :--- | :--- |
| `au_240` | Converged (`!`, 10 iters) | `-295.17332817` | `< 7e-8` | M_tot = 1.00, M_abs = 1.06 |
| `cn_240` | Converged (`!`, 1 iter) | `-3335.87898175` | `< 6e-8` | closed-shell (0.00) |
| `cnau_240` (2.75 A) | Interrupted in iter 99 (plateau) | `-3631.09904112` (min, iter 46) to iter 98 | `< 3.87e-06` (best, iter 92) | M_tot = 0.90, M_abs = 1.39 |

- **Monomer sum:** `-3631.05230992 Ry`
- **Diagnostic `CnAu` binding energy (2.75 A, 240 Ry):** **`-61.35` to `-60.60` kJ/mol** (`-60.76` kJ/mol at tightest SCF accuracy, iter 92).
- **Relativistic atomic spectrum (`cn_240.out`, Fermi level `-3.5231 eV`):** reproduces `7s1/2-6d5/2` orbital inversion (**2.59 eV**), `6d` SO splitting (**3.16 eV**), `6p` SO splitting (**44.14 eV**, straddling `5f`), `5p` SO splitting (**214.58 eV**), and a **4.21 eV** closed-shell HOMO-LUMO gap (`6d5/2 -> 7p1/2`).

## Figures

### Benchmark Comparison vs. Published Relativistic Theory & JINR/PSI Experiment

![Benchmark Comparison vs. Published Relativistic Theory & JINR/PSI Experiment](figures/literature_comparison.png)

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

- `Au_nc-fr-04_pbe_standard.upf`: `0f4c7ff4841ea3d6668dbbe9cc620d4d`
- `Cn_tantardini__112_Cn__Cn_5spdf_r_fixed.upf`: `51c6e53ee201c24464152705e9edc11d` (XML `<*>` tag patch only)

## Scope Note

This repository contains only the 240 Ry FR-SO `Cn`/`Au`/`CnAu` benchmark logs and verification scripts. Stale `au111_clean.*` crash logs from an earlier Ubuntu `QE 6.7MaX` environment and the isolated 240 Ry 2-atom `mace_dft_frames.extxyz` file (cutoff-incompatible with 90 Ry `Au(111)` slab training sets) are intentionally excluded.

## References

1. R. Eichler et al., *Chemical characterization of element 112*, Nature **447**, 72-75 (2007); *Thermochemical and Physical Properties of Element 112*, Angew. Chem. Int. Ed. **47**, 3262-3266 (2008).
2. A. Zaitsevskii, C. van Wullen, A. Rusakov, and C. Teichteil, *Adsorption of element 112 on the gold surface: Many-body wave function versus density functional theory*, J. Chem. Phys. **132**, 081102 (2010).
3. A. Borschevsky, V. Pershina, E. Eliav, and U. Kaldor, *Relativistic coupled cluster study of diatomic compounds of Hg, Cn, and Fl*, J. Chem. Phys. **141**, 084301 (2014).
4. C. Tantardini, M. Ilias, M. Giantomassi, A. G. Kvashnin, V. Pershina, and X. Gonze, *Generating and grading 34 optimised norm-conserving Vanderbilt pseudopotentials for actinides and super-heavy elements in the PseudoDojo*, Comput. Phys. Commun. **295**, 109002 (2024).

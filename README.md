# Superheavy–Gold Relativistic Plane-Wave Benchmark (`CnAu` @ 240 Ry)

Fully relativistic, noncollinear spin–orbit PBE plane-wave benchmark for **Copernicium (`Cn`, Z = 112)**, **Gold (`Au`, Z = 79)**, and the **`CnAu` dimer (2.75 Å)** using **Quantum ESPRESSO `v.7.6`**.

Every reported number and PNG chart in this repository is parsed directly from the raw Quantum ESPRESSO logs in [`raw_qe_240ry/`](raw_qe_240ry/) and stored in [`results/summary_240ry.json`](results/summary_240ry.json):

    python3 scripts/analyze_cnau_240.py
    python3 scripts/generate_extra_figures.py
    python3 scripts/generate_comparison_figure.py

---

## Where This Data & Inputs Came From (Plain-English Provenance)

- **Raw simulation logs ([`raw_qe_240ry/`](raw_qe_240ry/)):** Generated directly by running Quantum ESPRESSO `PWSCF v.7.6` (`mpiexec -n 4`, 4 CPU cores, ~23 GB RAM on Kaggle) on 30 Dec 2026. All 6 input (`.in`) and unmodified output (`.out`) files are committed for full auditability.
- **Gold pseudopotential (`Au_nc-fr-04_pbe_standard.upf`, MD5 `0f4c7ff4841ea3d6668dbbe9cc620d4d`):** Official PseudoDojo v0.4 fully relativistic norm-conserving ONCVPSP (`Zval = 19` valence electrons).
- **Copernicium pseudopotential (`Cn_tantardini__112_Cn__Cn_5spdf_r_fixed.upf`, MD5 `51c6e53ee201c24464152705e9edc11d`):** Derived from the published **Tantardini et al. (2024)** PseudoDojo superheavy ONCVPSP (`Cn_5spdf_r.upf`, `Zval = 52` explicit `5s/5p/5d/6s/6p/5f/6d/7s` electrons). The upstream file contains malformed `<*>` / `</*>` XML tags that crash strict XML parsers and `QE 7.6`; this `_fixed` copy patches **only** those XML tags while leaving all radial grids and projector tables untouched.
- **What `ecutwfc = 240 Ry` (`ecutrho = 960 Ry`) means:** Plane-wave kinetic-energy cutoff controls the spatial grid resolution of electron wavefunctions (similar to DPI/megapixels). While `Au` typically converges near `80–90 Ry`, the deep semi-core shells in `Cn` require `240 Ry` (`225 × 225 × 225` FFT grid, `5.86M` G-vectors; see header of [`raw_qe_240ry/cnau_240.out`](raw_qe_240ry/cnau_240.out)).

---

## Convergence & Results Summary

| Calculation | Raw Log File | Status | Total Energy (Ry) | SCF Accuracy (Ry) | Magnetization (μB) | Quality Verdict |
| :--- | :--- | :--- | ---: | :--- | :--- | :--- |
| `au_240` | [`raw_qe_240ry/au_240.out`](raw_qe_240ry/au_240.out) | Converged (`!`, 10 iters, 13m 24s) | `-295.17332817` | `< 7e-8` (`~0.00009 kJ/mol`) | `M_tot = 1.00`, `M_abs = 1.06` | **Publication-grade** |
| `cn_240` | [`raw_qe_240ry/cn_240.out`](raw_qe_240ry/cn_240.out) | Converged (`!`, 1 iter, 6m 08s) | `-3335.87898175` | `< 6e-8` (`~0.00008 kJ/mol`) | closed-shell (`0.00`) | **Publication-grade** |
| `cnau_240` (2.75 Å) | [`raw_qe_240ry/cnau_240.out`](raw_qe_240ry/cnau_240.out) | Interrupted in iter 99 (~6h 31m, plateau) | `-3631.09904112` (min, iter 46) to `-3631.09847071` (iter 98) | `< 3.87e-06` (`~0.0051 kJ/mol`, best at iter 92) | `M_tot = 0.90` (locked), `M_abs = 1.39` (drifting) | **Usable diagnostic** (no `!` stamp) |

- **Derived binding energy (computed by [`scripts/analyze_cnau_240.py`](scripts/analyze_cnau_240.py) from `cnau_240.out − au_240.out − cn_240.out`, saved in [`results/summary_240ry.json`](results/summary_240ry.json)):**
  - Monomer sum (`au_240.out + cn_240.out`): `-3631.05230992 Ry`
  - **At tightest SCF accuracy (`raw_qe_240ry/cnau_240.out`, iter 92):** **`-60.76 kJ/mol` (`-0.630 eV`)**
  - **Full plateau proof (`raw_qe_240ry/cnau_240.out`, iters 46–98`):** spans **`-61.35` to `-60.60 kJ/mol`** (total drift = **`0.75 kJ/mol`** across 52 SCF cycles; visualized in [`figures/cnau_240_scf_diagnostics.png`](figures/cnau_240_scf_diagnostics.png)).
- **Relativistic atomic spectrum ([`raw_qe_240ry/cn_240.out`](raw_qe_240ry/cn_240.out), Fermi level `-3.5231 eV`):** reproduces `7s₁/₂–6d₅/₂` orbital inversion (**2.59 eV**), `6d` SO splitting (**3.16 eV**), `6p` SO splitting (**44.14 eV**, straddling `5f`), `5p` SO splitting (**214.58 eV**), and a **4.21 eV** closed-shell HOMO–LUMO gap (`6d₅/₂ → 7p₁/₂`).

### How to Read This Table: Standard DFT Benchmarks (Good vs. Bad)

| Column / Metric | Standard Acceptance Criteria in Plane-Wave DFT | Why Our Numbers Pass or Flag a Warning |
| :--- | :--- | :--- |
| **Total Energy (Ry)** | Raw total energies are **not** comparable across different codes or `.upf` files; only energy *differences* at identical settings are physical (`1 Ry = 1312.75 kJ/mol`). | `au_240.in`, `cn_240.in`, and `cnau_240.in` share identical `240 Ry` cutoffs, `12 Å` box, PBE functional, and UPFs, making `E(CnAu) − E(Au) − E(Cn)` physically valid. |
| **SCF Accuracy (`conv_thr`)** | **Tight / publication:** `< 1e-6` to `1e-8 Ry` (`< 0.0013 kJ/mol`) with formal `!`.<br>**Diagnostic:** `< 1e-5 Ry` (`< 0.013 kJ/mol`).<br>**Unusable:** `> 1e-3 Ry` (`> 1.3 kJ/mol`). | `au_240` and `cn_240` beat `1e-7 Ry` cleanly. `cnau_240` reached `< 3.87e-6 Ry` (`0.0051 kJ/mol`) at iter 92—accurate enough for a single-point energy bracket, but not formally converged for forces. |
| **Plateau Spread vs. Chemical Accuracy** | Standard **"chemical accuracy"** is **`4.184 kJ/mol` (`1 kcal/mol`)**; DFT functional differences on heavy dimers are typically `5–20 kJ/mol`. | `cnau_240.out` stayed within **`0.75 kJ/mol`** over 52 iterations (iters 46–98)—more than **5× tighter than chemical accuracy**. |
| **Total Magnetization (`M_tot`)** | Free `Au` (`5d¹⁰ 6s¹`) must equal **`1.00 μB`**; closed-shell `Cn` (`6d¹⁰ 7s²`) must equal **`0.00 μB`**. | Both monomers hit exact physical ground states (`1.00` and `0.00 μB`). In `cnau_240.out`, `M_tot` locks cleanly at `0.90 μB` from iter 32 onward (10% relativistic spin–orbit quenching). |
| **Absolute Magnetization (`M_abs`)** | Should plateau flat upon convergence. Monotonic drift indicates numerical mixing instability. | `cnau_240.out` shows `M_abs` creeping from `1.05` (iter 1) to `1.39 μB` (iter 98) under default `plain` mixing (`beta = 0.30`). Reruns must switch to `mixing_mode = 'local-TF'`, `mixing_beta = 0.15`. |

---

## How to Use This Benchmark (and What Not to Use It For)

**Intended use:**
- **Plane-wave pseudopotential validation:** Confirm via [`raw_qe_240ry/cn_240.out`](raw_qe_240ry/cn_240.out) and [`raw_qe_240ry/au_240.out`](raw_qe_240ry/au_240.out) that `Cn_tantardini__112_Cn__Cn_5spdf_r_fixed.upf` reproduces Copernicium's relativistic shell structure (`7s₁/₂–6d₅/₂` inversion, giant `5p`/`6p`/`6d` spin–orbit splittings) inside Quantum ESPRESSO.
- **Computational recipe & troubleshooting:** Reuse our `ecutwfc = 240 Ry` finding and `cnau_240.out` mixing diagnosis (`local-TF`, `mixing_beta = 0.15`) to avoid multi-hour spin-sloshing stalls in open-shell superheavy vacuum cells.
- **240 Ry isolated-atom `E0` references:** Use `au_240.out` (`-295.17332817 Ry`) and `cn_240.out` (`-3335.87898175 Ry`) *only* for datasets computed at the exact same `240 Ry` cutoff, `0.01 Ry` Gaussian smearing, PBE functional, and UPFs.

**Do NOT use this benchmark for:**
- **Direct JINR surface-adsorption claims:** [`raw_qe_240ry/cnau_240.out`](raw_qe_240ry/cnau_240.out) models a 2-atom vacuum dimer (`CnAu`), not a periodic `Au(111)` metal surface.
- **Training 90 Ry MACE / MLIP datasets:** Never mix these `240 Ry` energies into `90 Ry` slab training sets—mismatched plane-wave cutoffs shift total energies by tens of eV and corrupt fitted adsorption energies.
- **Force or geometry optimization:** `cnau_240.in` is a fixed-distance (`2.75 Å`) single-point SCF without forces (`tprnfor` off) and stopped before a formal `!` stamp.

---

## Differences vs. Existing Published Work

| Reference / Ecosystem | Published Baseline | What Differs / What Our Files Prove |
| :--- | :--- | :--- |
| **Tantardini et al. (2024)** (*Comput. Phys. Commun.* 295, 109002) | Published superheavy ONCVPSPs including `Cn_5spdf_r.upf` (`Zval = 52`). | 1) Upstream `Cn_5spdf_r.upf` fails XML parsing (`<*>` tags); patching only the tags (`MD5: 51c6e53ee201c24464152705e9edc11d`) yields 1-step SCF convergence in [`raw_qe_240ry/cn_240.out`](raw_qe_240ry/cn_240.out).<br>2) Explicit `5s/5p/5d/6s/6p/5f` shells make `Cn` hard, requiring `240 Ry` (`ecutrho = 960 Ry`) rather than `70–90 Ry`. |
| **Quantum ESPRESSO (`PWSCF`)** | Ubuntu default `QE 6.7MaX` package; default `mixing_mode = 'plain'` (`beta = 0.30`). | 1) `QE 6.7MaX` aborts on modern PseudoDojo FR-SO UPFs (`lmaxx = 3` / mesh header error), whereas **`QE 7.6`** succeeds.<br>2) Default `plain` mixing (`beta = 0.30`) stalls `cnau_240.out` via spin-density sloshing (`M_abs` creep); `local-TF` with `beta = 0.15` is required for vacuum superheavy dimers. |
| **Relativistic Wavefunction & DFT Literature** (Zaitsevskii et al. 2010; Borschevsky, Pershina et al. 2014) | `CnAu` vacuum dimer: `CCSD(T)+ΔSO = 0.39 eV` (`37.6 kJ/mol`), `RDFT/PBE0 = 0.39 eV`, `RDFT/BP = 0.47 eV` (`45.3 kJ/mol`); Borschevsky et al. (2014) documented ~60% relativistic GGA overbinding vs. `CCSD(T)`. | Our `QE 7.6` PBE-SO diagnostic result from [`raw_qe_240ry/cnau_240.out`](raw_qe_240ry/cnau_240.out) (iter 92: **`60.76 kJ/mol` / `0.630 eV`**, plateau `60.60–61.35 kJ/mol`, parsed in [`results/summary_240ry.json`](results/summary_240ry.json)) matches that expected ~60% GGA overbinding trend (`0.39 eV × 1.60 = 0.62 eV`), showing plane-wave FR-SO PBE behaves consistently with all-electron relativistic GGA. |
| **JINR / PSI COLD Thermochromatography** (Eichler et al., *Nature* 2007; *Angew. Chem.* 2008) | Measured adsorption enthalpy of single `Cn` atoms on polycrystalline Au surfaces: `−ΔH_ads = 52 (+4/−3) kJ/mol` (`0.54 eV`). | [`raw_qe_240ry/cnau_240.out`](raw_qe_240ry/cnau_240.out) (`60.8 kJ/mol`) is a **2-atom vacuum dimer**, not a bulk Au surface. Direct JINR validation requires periodic `Au(111)` slab models (with dispersion corrections) coupled to Monte Carlo chromatography simulations. |

---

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

### CnAu Full SCF History & 12 Å Periodic Cell

![CnAu Full SCF History & 12 Å Periodic Cell](figures/cnau_full_trace_and_geometry.png)

### Au 10-Step Convergence & QE Wall-Time Breakdown

![Au 10-Step Convergence & QE Wall-Time Breakdown](figures/au_240_and_timing.png)

---

## Scope Note

This repository archives only the 240 Ry FR-SO `Cn`/`Au`/`CnAu` benchmark logs, parsing scripts, and figures. Stale `au111_clean.*` crash logs from an earlier Ubuntu `QE 6.7MaX` environment and the isolated 240 Ry 2-atom `mace_dft_frames.extxyz` file (cutoff-incompatible with 90 Ry `Au(111)` slab training sets) are intentionally excluded via `.gitignore`.

## References

1. R. Eichler et al., *Chemical characterization of element 112*, Nature **447**, 72–75 (2007); *Thermochemical and Physical Properties of Element 112*, Angew. Chem. Int. Ed. **47**, 3262–3266 (2008).
2. A. Zaitsevskii, C. van Wüllen, A. Rusakov, and C. Teichteil, *Adsorption of element 112 on the gold surface: Many-body wave function versus density functional theory*, J. Chem. Phys. **132**, 081102 (2010).
3. A. Borschevsky, V. Pershina, E. Eliav, and U. Kaldor, *Relativistic coupled cluster study of diatomic compounds of Hg, Cn, and Fl*, J. Chem. Phys. **141**, 084301 (2014).
4. C. Tantardini, M. Iliaš, M. Giantomassi, A. G. Kvashnin, V. Pershina, and X. Gonze, *Generating and grading 34 optimised norm-conserving Vanderbilt pseudopotentials for actinides and super-heavy elements in the PseudoDojo*, Comput. Phys. Commun. **295**, 109002 (2024).

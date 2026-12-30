#!/usr/bin/env python3
"""
Zvara-Eichler Microscopic Monte Carlo Thermochromatography Simulator
Maps adsorption enthalpies (-dH_ads on Au) to predicted deposition temperature
distributions along a JINR/PSI-style gold detector column.
"""
import argparse, csv, json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R_KJ = 8.314462618e-3   # kJ / (mol K)
TAU_0 = 1.0e-12         # s, surface vibration period (Frenkel eq.)

def simulate_column(dh_ads_kj, half_life_s, n_atoms=2500,
                    t_start=310.0, t_end=100.0, col_len_cm=32.0,
                    v_gas_cm_s=15.0, mean_jump_cm=0.25, seed=42):
    rng = np.random.default_rng(seed)
    grad = (t_start - t_end) / col_len_cm
    mean_life = half_life_s / np.log(2.0)

    dep_temps = np.empty(n_atoms)
    for i in range(n_atoms):
        t_decay = rng.exponential(mean_life)
        t_now = 0.0
        z = 0.0
        while t_now < t_decay and z < col_len_cm:
            dz = rng.exponential(mean_jump_cm)
            z = min(col_len_cm, z + dz)
            t_now += dz / v_gas_cm_s
            T_loc = max(t_end, t_start - grad * z)
            expo = min(dh_ads_kj / (R_KJ * T_loc), 60.0)
            tau_mean = TAU_0 * np.exp(expo)
            t_now += rng.exponential(tau_mean)
        dep_temps[i] = max(t_end, t_start - grad * z)
    return dep_temps

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nb3", help="Path to nb3_au111_slabs.json (optional)")
    ap.add_argument("--nb4", help="Path to nb4_au111_d3_sites.json (optional)")
    ap.add_argument("--out", default="figures/gold_thermochrom_predictions.png")
    ap.add_argument("--csv", default="thermochrom_mc/thermochrom_results.csv")
    args = ap.parse_args()

    cases = [
        ("Hg-185 (Ref 98 kJ/mol)",    98.0, 49.0, "literature_ref"),
        ("Cn-283 (Ref 52 kJ/mol)",    52.0,  4.0, "literature_ref"),
        ("Fl-289 (Weak 42 kJ/mol)",   42.0,  1.9, "literature_ref"),
        ("Fl-289 (Strong 78 kJ/mol)", 78.0,  1.9, "literature_ref"),
        ("Pb-212 (Ref 200 kJ/mol)",  200.0, 30.0, "literature_ref"),
    ]

    if args.nb3 and os.path.isfile(args.nb3):
        d3 = json.load(open(args.nb3)).get("adsorption_energies", {})
        cases = []
        hl = {"Hg": 49.0, "Pb": 30.0, "Fl": 1.9}
        for sym, v in d3.items():
            cases.append((f"{sym}/Au(111) PBE ({abs(v['e_ads_kjmol']):.1f} kJ/mol)", abs(v["e_ads_kjmol"]), hl.get(sym, 5.0), "nb3_pbe_slab"))

    if args.nb4 and os.path.isfile(args.nb4):
        d4 = json.load(open(args.nb4)).get("adsorption_energies_d3", {})
        hl = {"Hg": 49.0, "Pb": 30.0, "Fl": 1.9}
        for key, v in d4.items():
            sym = key.split("_")[0]
            cases.append((f"{key} vdW ({abs(v['e_ads_kjmol']):.1f} kJ/mol)", abs(v["e_ads_kjmol"]), hl.get(sym, 5.0), "nb4_pbed3_slab"))

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    os.makedirs(os.path.dirname(args.csv) or ".", exist_ok=True)

    fig, ax = plt.subplots(figsize=(9.2, 5.2), dpi=300)
    bins = np.linspace(100, 315, 44)
    rows = []
    print(f"{'System':34s} | {'-dH_ads (kJ/mol)':>16s} | {'Median T_dep (K)':>16s} | {'Cryo Trap (<110K)':>17s}")
    print("-" * 92)
    for label, dh, t_half, src in cases:
        temps = simulate_column(dh, t_half)
        med = float(np.median(temps))
        q25, q75 = float(np.percentile(temps, 25)), float(np.percentile(temps, 75))
        cryo_pct = 100.0 * float(np.mean(temps <= 110.0))
        inlet_sat = med >= 305.0
        rows.append([label, f"{dh:.2f}", f"{t_half:.1f}", f"{med:.1f}", f"{q25:.1f}", f"{q75:.1f}", f"{cryo_pct:.1f}", str(inlet_sat), src])
        print(f"{label:34s} | {dh:16.2f} | {med:16.1f} | {cryo_pct:15.1f} %")
        ax.hist(temps, bins=bins, density=True, histtype="step", linewidth=2.0, label=label)

    with open(args.csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["System", "minus_dH_ads_kJmol", "half_life_s", "median_T_dep_K", "q25_T_dep_K", "q75_T_dep_K", "cryo_trap_pct", "inlet_saturated", "Input_Source"])
        w.writerows(rows)

    ax.axvline(309.0, color="#555555", ls=":", lw=1.2)
    ax.text(306.5, ax.get_ylim()[1] * 0.72, "Warm inlet ceiling (~309 K):\nHg, Pb & Strong Fl stick immediately",
            ha="left", va="center", fontsize=7.8, color="#444444",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#cccccc", alpha=0.9))

    ax.invert_xaxis()
    ax.set_xlabel("Gold Detector Column Temperature T (K)  [Hot Inlet → Cold Cryo End]")
    ax.set_ylabel("Normalized Deposition Probability Density")
    ax.set_title("Simulated Zvara–Eichler Gold Thermochromatography Profiles (Literature Reference Inputs)")
    ax.legend(fontsize=8.2, loc="upper right")
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(args.out, dpi=300)
    plt.close()
    print(f"[OK] thermochrom_mc.py -> {args.out}, {args.csv}")

if __name__ == "__main__":
    main()

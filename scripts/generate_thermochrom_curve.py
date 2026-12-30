import csv
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.abspath("thermochrom_mc"))
from thermochrom_mc import simulate_column

with open("results/summary_240ry.json", "r", encoding="utf-8") as f:
    qe = json.load(f)
with open("dirac_flau_pes/flau_dirac_morse_summary.json", "r", encoding="utf-8") as f:
    dr = json.load(f)

dh_grid = np.linspace(24.0, 115.0, 24)
fl_med, fl_q25, fl_q75 = [], [], []
cn_med, cn_q25, cn_q75 = [], [], []

with open("thermochrom_mc/thermochrom_sweep.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["minus_dH_ads_kJmol", "Fl289_med_K", "Fl289_q25_K", "Fl289_q75_K", "Cn283_med_K", "Cn283_q25_K", "Cn283_q75_K"])
    for idx, dh in enumerate(dh_grid):
        t_fl = simulate_column(float(dh), 1.9, n_atoms=2000, seed=100 + idx)
        t_cn = simulate_column(float(dh), 4.0, n_atoms=2000, seed=200 + idx)
        fl_med.append(float(np.median(t_fl))); fl_q25.append(float(np.percentile(t_fl, 25))); fl_q75.append(float(np.percentile(t_fl, 75)))
        cn_med.append(float(np.median(t_cn))); cn_q25.append(float(np.percentile(t_cn, 25))); cn_q75.append(float(np.percentile(t_cn, 75)))
        w.writerow([f"{dh:.1f}", f"{fl_med[-1]:.1f}", f"{fl_q25[-1]:.1f}", f"{fl_q75[-1]:.1f}",
                    f"{cn_med[-1]:.1f}", f"{cn_q25[-1]:.1f}", f"{cn_q75[-1]:.1f}"])

fig, ax = plt.subplots(figsize=(9.4, 5.6), dpi=300)
ax.fill_between(dh_grid, fl_q25, fl_q75, color="#c0392b", alpha=0.14)
ax.plot(dh_grid, fl_med, "o-", color="#c0392b", lw=2.1, ms=4.2, label="Fl-289 ($t_{1/2}$ = 1.9 s) median & IQR")
ax.fill_between(dh_grid, cn_q25, cn_q75, color="#1f4e79", alpha=0.14)
ax.plot(dh_grid, cn_med, "s--", color="#1f4e79", lw=2.0, ms=4.2, label="Cn-283 ($t_{1/2}$ = 4.0 s) median & IQR")

ax.axhline(309.0, color="#555555", ls=":", lw=1.2)
ax.text(25.5, 312.5, "Warm inlet ceiling (~309 K): −ΔH_ads > 75 kJ/mol saturates at inlet", fontsize=8.0, color="#444444")
ax.axhline(110.0, color="#2980b9", ls=":", lw=1.1)
ax.text(113.5, 113.5, "Cryo trap (<110 K)", ha="right", fontsize=8.0, color="#2980b9")

# Surface literature markers (solid)
refs = [
    (42.0, 195.1, "Fl-289 Weak\n(42 kJ/mol)", "#c0392b", (-32, 18)),
    (52.0, 230.5, "Cn-283 JINR/PSI\n(52 kJ/mol)", "#1f4e79", (-36, -34)),
    (78.0, 308.7, "Fl-289 Strong\n(78 kJ/mol)", "#8e44ad", (-32, -32)),
    (98.0, 308.9, "Hg-185 Ref\n(98 kJ/mol)", "#d4a017", (-26, -32)),
]
for x0, y0, lbl, col, offset in refs:
    ax.scatter([x0], [y0], color=col, s=58, edgecolor="black", zorder=6)
    ax.annotate(lbl, xy=(x0, y0), xytext=offset, textcoords="offset points",
                fontsize=7.6, fontweight="bold", color=col,
                arrowprops=dict(arrowstyle="->", color=col, lw=1.1))

# Dashed vacuum-dimer reference lines (explicitly NOT surface energies)
qe_cn = abs(qe["cnau_best_acc_dE_kJmol"])
dr_fl = dr["De_kJmol"]
ax.axvline(qe_cn, color="#1f4e79", ls="--", lw=1.2, alpha=0.75)
ax.text(qe_cn + 0.9, 145, f"QE CnAu dimer\n({qe_cn:.1f} kJ/mol;\nvacuum only)", fontsize=7.3, color="#1f4e79")
ax.axvline(dr_fl, color="#c0392b", ls="--", lw=1.2, alpha=0.75)
ax.text(dr_fl + 0.9, 145, f"DIRAC FlAu dimer\n(De={dr_fl:.1f} kJ/mol;\nvacuum only)", fontsize=7.3, color="#c0392b")

ax.set_xlabel(r"Surface Adsorption Enthalpy $-\Delta H_{\mathrm{ads}}$ on Au (kJ/mol)")
ax.set_ylabel("Predicted Median Deposition Temperature $T_{\\mathrm{dep}}$ (K)")
ax.set_title("Gold Thermochromatography Calibration Curve: Deposition Temperature vs. Adsorption Enthalpy")
ax.set_xlim(24, 115)
ax.set_ylim(95, 328)
ax.grid(True, alpha=0.28)
ax.legend(loc="lower right", fontsize=8.3)
plt.tight_layout()
plt.savefig("figures/thermochrom_calibration_curve.png")
plt.close()
print("[OK] generate_thermochrom_curve.py")

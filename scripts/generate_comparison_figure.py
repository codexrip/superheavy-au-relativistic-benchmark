import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EV_TO_KJMOL = 96.48533212
os.makedirs("figures", exist_ok=True)

with open("results/summary_240ry.json", "r", encoding="utf-8") as f:
    d = json.load(f)

our_best_acc = abs(d["cnau_best_acc_dE_kJmol"])
our_lo = abs(d["cnau_last_dE_kJmol"])
our_hi = abs(d["cnau_best_energy_dE_kJmol"])

# Verified peer-reviewed reference magnitudes (kJ/mol)
entries = [
    {
        "label": "This work: QE 7.6 PBE-SO\n(240 Ry, CnAu @ 2.75 Å, plateau)",
        "val": our_best_acc,
        "err_lo": our_best_acc - our_lo,
        "err_hi": our_hi - our_best_acc,
        "color": "#1f4e79",
        "group": "dimer",
        "note": f"{our_best_acc:.1f} kJ/mol ({our_best_acc/EV_TO_KJMOL:.2f} eV)\n[plateau: {our_lo:.1f}–{our_hi:.1f}]",
    },
    {
        "label": "Zaitsevskii et al. (2010)\n2c RDFT/BP (RECP, CnAu @ 2.73 Å)",
        "val": 0.47 * EV_TO_KJMOL,
        "err_lo": 0.0,
        "err_hi": 0.0,
        "color": "#2980b9",
        "group": "dimer",
        "note": f"{0.47*EV_TO_KJMOL:.1f} kJ/mol (0.47 eV)",
    },
    {
        "label": "Zaitsevskii et al. (2010)\n2c RDFT/PBE0 (RECP, CnAu @ 2.74 Å)",
        "val": 0.39 * EV_TO_KJMOL,
        "err_lo": 0.0,
        "err_hi": 0.0,
        "color": "#5dade2",
        "group": "dimer",
        "note": f"{0.39*EV_TO_KJMOL:.1f} kJ/mol (0.39 eV)",
    },
    {
        "label": "Zaitsevskii et al. (2010)\nCCSD(T)+ΔSO (CnAu @ 2.73 Å)",
        "val": 0.39 * EV_TO_KJMOL,
        "err_lo": 0.0,
        "err_hi": 0.0,
        "color": "#27ae60",
        "group": "dimer",
        "note": f"{0.39*EV_TO_KJMOL:.1f} kJ/mol (0.39 eV)",
    },
    {
        "label": "Zaitsevskii et al. (2010)\nMBPT[3/2]+ΔSO (CnAu @ 2.78 Å)",
        "val": 0.37 * EV_TO_KJMOL,
        "err_lo": 0.0,
        "err_hi": 0.0,
        "color": "#16a085",
        "group": "dimer",
        "note": f"{0.37*EV_TO_KJMOL:.1f} kJ/mol (0.37 eV)",
    },
    {
        "label": "JINR / PSI COLD Expt. (Eichler 2007/08)\nCn on Au surface (−ΔH_ads)",
        "val": 52.0,
        "err_lo": 3.0,
        "err_hi": 4.0,
        "color": "#c0392b",
        "group": "surface",
        "note": "52 (+4/−3) kJ/mol (0.54 eV)",
    },
]

# Y positions with an explicit gap between vacuum dimers and gold surface experiment
y_pos = [6.0, 5.0, 4.0, 3.0, 2.0, 0.5]

fig, ax = plt.subplots(figsize=(10.2, 5.8), dpi=300)

# Highlight expected relativistic GGA ~+60% overbinding band vs CCSD(T) (Borschevsky et al. 2014)
gga_expected = 0.39 * EV_TO_KJMOL * 1.60
ax.axvline(gga_expected, color="#7f8c8d", ls=":", lw=1.4, zorder=1)
ax.text(gga_expected + 0.8, 3.0,
        f"Expected GGA (~+60% vs CCSD(T))\nBorschevsky et al. (2014): ~{gga_expected:.0f} kJ/mol",
        fontsize=7.6, color="#555555", va="center",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#cccccc", alpha=0.92))

for y, e in zip(y_pos, entries):
    ax.barh(y, e["val"], height=0.58, color=e["color"], edgecolor="#222222", alpha=0.88, zorder=3)
    if e["err_lo"] > 0 or e["err_hi"] > 0:
        ax.errorbar(e["val"], y, xerr=[[e["err_lo"]], [e["err_hi"]]],
                    fmt="none", ecolor="black", elinewidth=1.6, capsize=4, zorder=4)
    x_text = e["val"] + e["err_hi"] + 1.2
    ax.text(x_text, y, e["note"], va="center", ha="left", fontsize=8.1,
            fontweight="bold" if e["color"] in ("#1f4e79", "#c0392b") else "normal",
            color="#111111")

# Divider between 2-atom vacuum dimers and real gold surface experiment
ax.axhline(1.25, color="#888888", ls="--", lw=1.2)
ax.text(0.8, 1.38, "▲  2-Atom CnAu Dimer in Vacuum (Theory)", fontsize=8.2, fontweight="bold", color="#1f4e79")
ax.text(0.8, 1.02, "▼  Macroscopic Au Surface (Experiment — not directly equal to vacuum dimer)",
        fontsize=8.2, fontweight="bold", color="#c0392b")

ax.set_yticks(y_pos)
ax.set_yticklabels([e["label"] for e in entries], fontsize=8.3)
ax.set_xlim(0, 86)
ax.set_ylim(-0.2, 6.75)
ax.set_xlabel(r"Interaction Energy Magnitude: $\vert{}\Delta E_{\mathrm{bind}}\vert{}$, $D_e$, or $-\Delta H_{\mathrm{ads}}$ (kJ/mol)")
ax.grid(axis="x", alpha=0.25, zorder=0)

# Twin top axis in eV
ax_top = ax.twiny()
ax_top.set_xlim(0, 86 / EV_TO_KJMOL)
ax_top.set_xlabel("Energy Magnitude (eV)")

ax.set_title("CnAu Dimer Benchmark (QE 7.6 @ 240 Ry) vs. Published Theory & JINR/PSI Surface Expt.",
             fontsize=11.8, fontweight="bold", pad=14)

plt.tight_layout()
plt.savefig("figures/literature_comparison.png")
plt.close()
print("Saved figures/literature_comparison.png")

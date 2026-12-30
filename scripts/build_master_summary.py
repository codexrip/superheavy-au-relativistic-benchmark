import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

with open("results/summary_240ry.json", "r", encoding="utf-8") as f:
    qe = json.load(f)
with open("dirac_flau_pes/flau_dirac_morse_summary.json", "r", encoding="utf-8") as f:
    dr = json.load(f)
with open("dirac_flau_pes/dirac_flau_8pt_pes_v2z.json", "r", encoding="utf-8") as f:
    dr_pes = json.load(f)

mc_rows = list(csv.DictReader(open("thermochrom_mc/thermochrom_results.csv", encoding="utf-8")))

master = [
    ["au_240 (Au atom)", "QE v.7.6 FR-SO PBE (240 Ry)", "Converged (!, 10 iters, <7e-8 Ry)",
     f"E = {qe['au_240_Ry']:.8f} Ry | M_tot = 1.00 uB", "raw_qe_240ry/au_240.out",
     "Publication-grade", "240 Ry E0 baseline & relativistic Au spectrum", "Do not mix into 90 Ry datasets"],
    ["cn_240 (Cn atom)", "QE v.7.6 FR-SO PBE (240 Ry)", "Converged (!, 1 iter, <6e-8 Ry)",
     f"E = {qe['cn_240_Ry']:.8f} Ry | 7s-6d inv = {qe['cn_7s_6d52_inversion_eV']:.2f} eV", "raw_qe_240ry/cn_240.out",
     "Publication-grade", "Patched Cn UPF validation & 240 Ry E0", "Do not mix into 90 Ry datasets"],
    ["cnau_240 (2.75 A)", "QE v.7.6 FR-SO PBE (240 Ry)", "Interrupted iter 99 (plateau <3.87e-6 Ry)",
     f"dE = {qe['cnau_best_acc_dE_kJmol']:.2f} kJ/mol (plateau {qe['cnau_best_energy_dE_kJmol']:.2f} to {qe['cnau_last_dE_kJmol']:.2f})",
     "raw_qe_240ry/cnau_240.out", "Usable diagnostic (no !)", "Cutoff/mixing benchmark & GGA overbinding check", "No forces; not Au(111) surface"],
    ["FlAu 8-pt PES (2.50-4.00 A)", "DIRAC26.1 X2C/PBE dyall.v2z (CP)", "24/24 jobs valid (ghosts converged; dimers acceptable 1e-6)",
     f"Re = {dr['Re_A']:.3f} A | De = {dr['De_kJmol']:.2f} kJ/mol | w_e = {dr['omega_e_cm1']:.1f} cm-1",
     "dirac_flau_pes/dirac_flau_8pt_pes_v2z.json", "Publication-grade dimer PES", "All-electron FlAu reference & BSSE audit (4.09 kJ/mol)", "Not periodic Au(111) MACE training"],
    ["flau280_v3z_dimer (2.80 A)", "DIRAC26.1 X2C/PBE dyall.v3z", "Aborted at 9 s (AMFI relscf iteration limit, not RAM)",
     "32 linearly dependent functions deleted -> relscf abort", "dirac_flau_pes/v3z_amfi_abort_excerpt.txt",
     "Documented failure", "Reproducible basis-set linear-dependence record", "No energy extracted"],
]
for r in mc_rows:
    master.append([
        f"MC: {r['System']}", "Zvara-Eichler MC (310->100 K, 32 cm)", "Completed (2500 atoms, seed=42)",
        f"Median T_dep = {r['median_T_dep_K']} K | Cryo = {r['cryo_trap_pct']}%",
        "thermochrom_mc/thermochrom_results.csv", "Baseline column calibration",
        "Maps -dH_ads to detector T_dep", "Uses literature refs until NB 3/4 slabs finish"
    ])

with open("results/master_benchmark_table.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["System", "Code_and_Method", "Convergence_Status", "Key_Result", "Primary_Proof_File", "Quality_Verdict", "Intended_Use", "Prohibited_Use"])
    w.writerows(master)

# Repo-wide visual scope map: figures/method_scope_overview.png
items = [
    ("DIRAC26.1 FlAu Dimer (v2z CP)\nMorse De (8-pt PES, Re=2.85 A)", dr["De_kJmol"], 0.0, 0.0, "#8e44ad"),
    ("QE v.7.6 CnAu Dimer (240 Ry)\n2.75 A plateau (iter 92)", abs(qe["cnau_best_acc_dE_kJmol"]),
     abs(qe["cnau_best_acc_dE_kJmol"]) - abs(qe["cnau_last_dE_kJmol"]),
     abs(qe["cnau_best_energy_dE_kJmol"]) - abs(qe["cnau_best_acc_dE_kJmol"]), "#1f4e79"),
    ("Zaitsevskii (2010) CnAu Dimer\nCCSD(T)+dSO (wavefunction ref)", 37.63, 0.0, 0.0, "#27ae60"),
    ("JINR/PSI Expt. Cn on Au Surface\nCOLD thermochrom (-dH_ads)", 52.0, 3.0, 4.0, "#c0392b"),
    ("Kaggle NB 3/4 Periodic Au(111)\nHg, Pb, Fl slabs (PBE & PBE+D3)", 0.0, 0.0, 0.0, "#bdc3c7"),
]
y_pos = [4.6, 3.6, 2.6, 1.3, 0.3]

fig, ax = plt.subplots(figsize=(10.2, 5.2), dpi=300)
for y, (lbl, val, elo, ehi, col) in zip(y_pos, items):
    if val > 0:
        ax.barh(y, val, height=0.56, color=col, edgecolor="#222222", alpha=0.88)
        if elo > 0 or ehi > 0:
            ax.errorbar(val, y, xerr=[[elo], [ehi]], fmt="none", ecolor="black", elinewidth=1.5, capsize=4)
        ax.text(val + ehi + 1.4, y, f"{val:.1f} kJ/mol", va="center", fontsize=8.6, fontweight="bold")
    else:
        ax.barh(y, 88, height=0.52, color="#ecf0f1", edgecolor="#95a5a6", ls="--", hatch="//")
        ax.text(44, y, "IN PROGRESS (Kaggle NB 3 & NB 4: periodic Au(111) slabs — required for direct JINR match)",
                ha="center", va="center", fontsize=8.0, color="#555555", fontweight="bold")

ax.axhline(1.95, color="#666666", ls="--", lw=1.2)
ax.text(1.0, 2.08, "▲  2-Atom Vacuum Dimers (Completed in This Repo)", fontsize=8.2, fontweight="bold", color="#1f4e79")
ax.text(1.0, 1.72, "▼  Macroscopic Gold Surface Regime (Expt. & Incoming Slab Benchmarks)", fontsize=8.2, fontweight="bold", color="#c0392b")

ax.set_yticks(y_pos)
ax.set_yticklabels([i[0] for i in items], fontsize=8.3)
ax.set_xlim(0, 96)
ax.set_ylim(-0.3, 5.3)
ax.set_xlabel("Interaction Energy Magnitude (kJ/mol)")
ax.set_title("Repository Scope Overview: Verified Vacuum Dimers vs. Surface Adsorption Regime", fontsize=11.4, fontweight="bold")
ax.grid(axis="x", alpha=0.25)
plt.tight_layout()
plt.savefig("figures/method_scope_overview.png")
plt.close()
print("[OK] build_master_summary.py")

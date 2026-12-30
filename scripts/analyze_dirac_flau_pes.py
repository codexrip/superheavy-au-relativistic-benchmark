import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

HA_TO_KJ = 2625.499639
EV_TO_KJMOL = 96.48533212

with open("dirac_flau_pes/dirac_flau_8pt_pes_v2z.json", "r", encoding="utf-8") as f:
    data = json.load(f)

keys_all = sorted(data["pes_kjmol"].keys(), key=float)
R = np.array([float(k) for k in keys_all])
E = np.array([float(data["pes_kjmol"][k]) for k in keys_all])
is_prior = np.array([k in ("2.80", "3.00") for k in keys_all])

def morse(r, De, a, re):
    return De * ((1.0 - np.exp(-a * (r - re))) ** 2 - 1.0)

def morse_force_ev_a(r, De, a, re):
    exp_term = np.exp(-a * (r - re))
    dv_dr_kj = 2.0 * a * De * (1.0 - exp_term) * exp_term
    return -dv_dr_kj / EV_TO_KJMOL

popt, _ = curve_fit(morse, R, E, p0=[79.0, 1.4, 2.85])
De, a, re = [float(x) for x in popt]
E_fit = morse(R, De, a, re)
resid = E - E_fit
rmse = float(np.sqrt(np.mean(resid ** 2)))

mu_kg = ((289.0 * 197.0) / (289.0 + 197.0)) * 1.66053906660e-27
k_N_m = (2.0 * De * a ** 2) * 0.166053906660
omega_cm1 = float((np.sqrt(k_N_m / mu_kg)) / (2.0 * np.pi * 2.99792458e10))
zpe_kj = float(0.5 * omega_cm1 * 0.011962656)
D0 = float(De - zpe_kj)

raw = data["raw_ha"]
raw_keys = sorted(raw.keys(), key=float)
R_bsse = np.array([float(k) for k in raw_keys])
ref_k = raw_keys[-1]  # 4.00 A reference
au_drift_map = {k: (raw[k]["au_gh"] - raw[ref_k]["au_gh"]) * HA_TO_KJ for k in raw_keys}
fl_drift_map = {k: (raw[k]["fl_gh"] - raw[ref_k]["fl_gh"]) * HA_TO_KJ for k in raw_keys}
au_drift_kj = np.array([au_drift_map[k] for k in raw_keys])
fl_drift_kj = np.array([fl_drift_map[k] for k in raw_keys])
tot_drift_kj = au_drift_kj + fl_drift_kj

summary = {
    "method": "DIRAC26.1 X2C/PBE dyall.v2z (CP-corrected)",
    "n_points": len(keys_all),
    "n_points_with_raw_ha": len(raw_keys),
    "R_range_A": [float(R[0]), float(R[-1])],
    "Re_A": round(re, 4),
    "De_kJmol": round(De, 2),
    "De_eV": round(De / EV_TO_KJMOL, 4),
    "a_invA": round(a, 4),
    "omega_e_cm1": round(omega_cm1, 1),
    "ZPE_kJmol": round(zpe_kj, 3),
    "D0_kJmol": round(D0, 2),
    "morse_RMSE_kJmol": round(rmse, 3),
    "bsse_drift_250_vs_400_kJmol": {
        "au_gh": round(float(abs(au_drift_kj[0])), 2),
        "fl_gh": round(float(abs(fl_drift_kj[0])), 2),
        "total": round(float(abs(tot_drift_kj[0])), 2),
    },
}
with open("dirac_flau_pes/flau_dirac_morse_summary.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2)

# Write upgraded CSV table with BSSE ghost-drift columns
with open("dirac_flau_pes/flau_dirac_8pt_table.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow([
        "R_A", "E_dimer_Ha", "E_fl_gh_Ha", "E_au_gh_Ha",
        "E_bind_CP_kJmol", "E_bind_CP_eV", "Morse_fit_kJmol", "Residual_kJmol",
        "au_gh_drift_vs_400_kJmol", "fl_gh_drift_vs_400_kJmol", "total_bsse_drift_kJmol", "Batch"
    ])
    for k, rv, ev, fv, res in zip(keys_all, R, E, E_fit, resid):
        batch = "runs_dimer_v2z" if k in ("2.80", "3.00") else "M6800_batch_v2z"
        if k in raw:
            ed, ef, ea = f"{raw[k]['dimer']:.8f}", f"{raw[k]['fl_gh']:.8f}", f"{raw[k]['au_gh']:.8f}"
            ad, fd = abs(au_drift_map[k]), abs(fl_drift_map[k])
            td = ad + fd
            ads, fds, tds = f"{ad:.3f}", f"{fd:.3f}", f"{td:.3f}"
        else:
            ed = ef = ea = ads = fds = tds = ""
        w.writerow([f"{rv:.2f}", ed, ef, ea, f"{ev:.2f}", f"{ev/EV_TO_KJMOL:.4f}", f"{fv:.2f}", f"{res:+.2f}", ads, fds, tds, batch])

# --- Chart 1: FlAu 8-Point PES + Morse Fit + Residual Strip ---
r_grid = np.linspace(2.40, 4.25, 300)
fig, (ax, ax_r) = plt.subplots(2, 1, figsize=(8.8, 6.2), dpi=300, sharex=True,
                               gridspec_kw={"height_ratios": [3.4, 1.0], "hspace": 0.08})

ax.plot(r_grid, morse(r_grid, De, a, re), color="#1f4e79", lw=2.2, label=f"Morse fit (RMSE = {rmse:.2f} kJ/mol)")
ax.scatter(R[~is_prior], E[~is_prior], color="#c0392b", marker="o", s=62, zorder=5, edgecolor="black",
           label="M6800 local batch (6 distances, dyall.v2z CP)")
ax.scatter(R[is_prior], E[is_prior], color="#e67e22", marker="D", s=64, zorder=6, edgecolor="black",
           label="Prior runs_dimer batch (2.80 & 3.00 Å, dyall.v2z CP)")
ax.axvline(re, color="#555555", ls="--", lw=1.1)
ax.axhline(0.0, color="black", ls=":", lw=1.0)
ax.annotate(
    f"Fitted Minimum:\n$R_e$ = {re:.3f} Å\n$D_e$ = {De:.2f} kJ/mol ({De/EV_TO_KJMOL:.3f} eV)\n$D_0$ = {D0:.2f} kJ/mol (ZPE = {zpe_kj:.2f})\n$\\omega_e$ = {omega_cm1:.1f} cm$^{{-1}}$",
    xy=(re, -De), xytext=(re + 0.34, -De + 20),
    arrowprops=dict(arrowstyle="->", color="#1f4e79", lw=1.5),
    fontsize=8.5,
    bbox=dict(boxstyle="round,pad=0.36", facecolor="white", edgecolor="#1f4e79", alpha=0.95),
)
ax.set_ylabel("CP-Corrected $E_{\\mathrm{bind}}$ (kJ/mol)")
ax.set_title("FlAu Relativistic Potential Energy Curve (DIRAC26.1 X2C/PBE, dyall.v2z CP)")
ax.set_ylim(-92, 6)
ax.grid(True, alpha=0.28)
ax.legend(loc="lower right", fontsize=8.2)

ax_r.axhline(0.0, color="black", ls="--", lw=1.0)
ax_r.vlines(R, 0.0, resid, color="#7f8c8d", lw=1.2)
ax_r.scatter(R[~is_prior], resid[~is_prior], color="#c0392b", marker="o", s=40, edgecolor="black", zorder=5)
ax_r.scatter(R[is_prior], resid[is_prior], color="#e67e22", marker="D", s=42, edgecolor="black", zorder=5)
ax_r.axvline(re, color="#555555", ls="--", lw=1.1)
ax_r.set_ylabel("Data − Fit\n(kJ/mol)", fontsize=8.5)
ax_r.set_xlabel("Fl–Au Internuclear Distance $R$ (Å)")
ax_r.set_xlim(2.40, 4.25)
lim_r = max(2.2, float(np.max(np.abs(resid))) * 1.35)
ax_r.set_ylim(-lim_r, lim_r)
ax_r.grid(True, alpha=0.28)

plt.tight_layout()
plt.savefig("figures/flau_dirac_pes_morse.png")
plt.close()

# --- Chart 2: BSSE Ghost-Basis Drift & Vacuum Dimer Restoring Force ---
au_250 = abs(au_drift_kj[0])
fl_250 = abs(fl_drift_kj[0])
tot_250 = abs(tot_drift_kj[0])

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.9), dpi=300)
ax1.plot(R_bsse, np.abs(tot_drift_kj), "o-", color="#1f4e79", lw=2.0, ms=5.5,
         label=f"Total BSSE drift ({tot_250:.2f} kJ/mol @ 2.50 Å)")
ax1.plot(R_bsse, np.abs(au_drift_kj), "s--", color="#d4a017", lw=1.8, ms=5.2,
         label=f"Au + Fl_ghost ({au_250:.2f} kJ/mol @ 2.50 Å)")
ax1.plot(R_bsse, np.abs(fl_drift_kj), "^:", color="#27ae60", lw=1.8, ms=5.2,
         label=f"Fl + Au_ghost ({fl_250:.2f} kJ/mol @ 2.50 Å)")
ax1.axhline(4.184, color="#c0392b", ls=":", lw=1.2, label="Chemical accuracy (4.18 kJ/mol)")
ax1.set_xlabel("Fl–Au Distance $R$ (Å)")
ax1.set_ylabel("Ghost Stabilization vs. 4.00 Å (kJ/mol)")
ax1.set_title("A. Basis Set Superposition Error (BSSE) Across All 8 Distances")
ax1.grid(True, alpha=0.28)
ax1.legend(loc="upper right", fontsize=7.8)

F_grid = morse_force_ev_a(r_grid, De, a, re)
ax2.plot(r_grid, F_grid, color="#8e44ad", lw=2.2, label=r"Morse restoring force $F(R) = -dV/dR$")
ax2.axhline(0.0, color="black", ls="--", lw=1.1)
ax2.axvline(re, color="#555555", ls="--", lw=1.1)
ax2.fill_between(r_grid, F_grid, 0, where=(F_grid > 0), color="#c0392b", alpha=0.14, label="Repulsive wall ($R < R_e$)")
ax2.fill_between(r_grid, F_grid, 0, where=(F_grid < 0), color="#2980b9", alpha=0.14, label="Attractive well ($R > R_e$)")
ax2.scatter([re], [0.0], color="black", s=45, zorder=5)
ax2.text(re + 0.06, 0.25, f"$F = 0$ at $R_e$ = {re:.3f} Å", fontsize=8.4, fontweight="bold")
ax2.set_xlabel("Fl–Au Distance $R$ (Å)")
ax2.set_ylabel("Force $F(R)$ (eV/Å)")
ax2.set_title("B. Vacuum Dimer Restoring Force (Not Periodic Slab Training Force)")
ax2.set_xlim(2.40, 4.25)
ax2.grid(True, alpha=0.28)
ax2.legend(loc="upper right", fontsize=7.8)

plt.suptitle("FlAu DIRAC26.1 X2C/PBE (dyall.v2z): Counterpoise BSSE Audit & Vacuum Force Profile", fontsize=11.4, fontweight="bold")
plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig("figures/flau_bsse_and_force.png")
plt.close()
print("[OK] analyze_dirac_flau_pes.py")

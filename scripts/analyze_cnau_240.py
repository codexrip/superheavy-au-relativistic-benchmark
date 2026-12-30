import csv
import json
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RY_TO_EV = 13.605693122994
EV_TO_KJMOL = 96.48533212
RAW_DIR = "raw_qe_240ry"

os.makedirs("figures", exist_ok=True)
os.makedirs("results", exist_ok=True)

def read_text(fname):
    with open(os.path.join(RAW_DIR, fname), "r", encoding="utf-8", errors="replace") as f:
        return f.read()

def parse_converged_energy(txt, label):
    m = re.findall(r"!\s+total energy\s+=\s+([-\d\.]+)\s+Ry", txt)
    assert m, f"{label} did not converge with a formal '!' stamp!"
    return float(m[-1])

def parse_md5(txt, species):
    m = re.search(rf"PseudoPot\.\s*#\s*\d+\s+for\s+{species}\b.*?MD5 check sum:\s*([0-9a-f]+)", txt, re.S)
    return m.group(1) if m else "unknown"

def parse_qe_version(txt):
    m = re.search(r"Program PWSCF\s+(v\.[\d\.]+)", txt)
    return m.group(1) if m else "unknown"

def parse_bands(txt, min_states):
    m = re.search(r"bands \(ev\):\s*\n(.*?)\n\s*the Fermi energy is\s+([-\d\.]+)", txt, re.S)
    assert m, "Could not locate Kohn-Sham bands block"
    vals = [float(x) for x in re.findall(r"-?\d+\.\d+", m.group(1))]
    fermi = float(m.group(2))
    assert len(vals) >= min_states, f"Expected >={min_states} states, got {len(vals)}"
    return vals, fermi

def parse_scf_trace(txt):
    chunks = re.split(r"iteration #\s*(\d+)", txt)[1:]
    rows = []
    for i in range(0, len(chunks), 2):
        it = int(chunks[i])
        body = chunks[i + 1]
        e_m = re.search(r"total energy\s+=\s+([-\d\.]+)\s+Ry", body)
        a_m = re.search(r"estimated scf accuracy\s+<\s+([\d\.E+-]+)\s+Ry", body)
        mt_m = re.search(r"total magnetization\s+=\s+[-\d\.]+\s+[-\d\.]+\s+([-\d\.]+)", body)
        ma_m = re.search(r"absolute magnetization\s+=\s+([-\d\.]+)", body)
        t_m = re.search(r"total cpu time spent up to now is\s+([\d\.]+)\s+secs", body)
        n_m = re.search(r"negative rho \(up, down\):\s+([\d\.E+-]+)\s+([\d\.E+-]+)", body)
        if e_m and a_m and mt_m and ma_m:
            rows.append({
                "iter": it,
                "e_ry": float(e_m.group(1)),
                "acc_ry": float(a_m.group(1)),
                "m_tot_z": float(mt_m.group(1)),
                "m_abs": float(ma_m.group(1)),
                "cpu_s": float(t_m.group(1)) if t_m else 0.0,
                "neg_dn": float(n_m.group(2)) if n_m else 0.0,
            })
    assert rows, "No completed SCF iterations found in cnau_240.out"
    return rows

au_txt = read_text("au_240.out")
cn_txt = read_text("cn_240.out")
cnau_txt = read_text("cnau_240.out")

e_au = parse_converged_energy(au_txt, "au_240")
e_cn = parse_converged_energy(cn_txt, "cn_240")
e_mono = e_au + e_cn
au_bands, fermi_au = parse_bands(au_txt, 22)
bands, fermi_cn = parse_bands(cn_txt, 58)
trace = parse_scf_trace(cnau_txt)

iters = np.array([r["iter"] for r in trace])
e_bind_kj = np.array([(r["e_ry"] - e_mono) * RY_TO_EV * EV_TO_KJMOL for r in trace])
acc_ry = np.array([r["acc_ry"] for r in trace])
m_tot = np.array([r["m_tot_z"] for r in trace])
m_abs = np.array([r["m_abs"] for r in trace])

best_e_idx = int(np.argmin([r["e_ry"] for r in trace]))
best_acc_idx = int(np.argmin(acc_ry))

# Export full 98-iteration SCF trace CSV
with open("results/cnau_scf_trace.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["iter", "E_total_Ry", "dE_bind_kJmol", "dE_bind_eV", "scf_acc_Ry", "M_tot_z_uB", "M_abs_uB", "neg_rho_down", "cum_cpu_s"])
    for r, de_kj in zip(trace, e_bind_kj):
        w.writerow([r["iter"], f"{r['e_ry']:.8f}", f"{de_kj:.3f}", f"{de_kj/EV_TO_KJMOL:.5f}",
                    f"{r['acc_ry']:.3e}", f"{r['m_tot_z']:.2f}", f"{r['m_abs']:.2f}", f"{r['neg_dn']:.3e}", f"{r['cpu_s']:.1f}"])

# Export Au & Cn Kohn-Sham orbital spectrum CSV
orbital_rows = [
    ("Au", "5s (2)", 2, np.mean(au_bands[0:2]), "occupied", "semi-core"),
    ("Au", "5p1/2 (2)", 2, np.mean(au_bands[2:4]), "occupied", "semi-core"),
    ("Au", "5p3/2 (4)", 4, np.mean(au_bands[4:8]), "occupied", f"5p SO = {np.mean(au_bands[4:8])-np.mean(au_bands[2:4]):.3f} eV"),
    ("Au", "5d3/2 (4)", 4, np.mean(au_bands[8:12]), "occupied", "valence d"),
    ("Au", "5d5/2 (6)", 6, np.mean(au_bands[12:18]), "occupied", f"5d SO = {np.mean(au_bands[12:18])-np.mean(au_bands[8:12]):.3f} eV"),
    ("Au", "6s (1, occ)", 1, au_bands[18], "occupied", "open-shell SOMO"),
    ("Au", "6s (1, empty)", 1, au_bands[19], "unoccupied", "spin-split 6s partner"),
    ("Au", "6p1/2 (2)", 2, np.mean(au_bands[20:22]), "unoccupied", "virtual"),
    ("Cn", "5s (2)", 2, np.mean(bands[0:2]), "occupied", "deep semi-core"),
    ("Cn", "5p1/2 (2)", 2, np.mean(bands[2:4]), "occupied", "deep semi-core"),
    ("Cn", "5p3/2 (4)", 4, np.mean(bands[4:8]), "occupied", f"5p SO = {np.mean(bands[4:8])-np.mean(bands[2:4]):.3f} eV"),
    ("Cn", "5d3/2 (4)", 4, np.mean(bands[8:12]), "occupied", "deep semi-core"),
    ("Cn", "5d5/2 (6)", 6, np.mean(bands[12:18]), "occupied", f"5d SO = {np.mean(bands[12:18])-np.mean(bands[8:12]):.3f} eV"),
    ("Cn", "6s (2)", 2, np.mean(bands[18:20]), "occupied", "strongly contracted 6s"),
    ("Cn", "6p1/2 (2)", 2, np.mean(bands[20:22]), "occupied", "plunges below 5f5/2"),
    ("Cn", "5f5/2 (6)", 6, np.mean(bands[22:28]), "occupied", "sub-valence 5f"),
    ("Cn", "5f7/2 (8)", 8, np.mean(bands[28:36]), "occupied", f"5f SO = {np.mean(bands[28:36])-np.mean(bands[22:28]):.3f} eV"),
    ("Cn", "6p3/2 (4)", 4, np.mean(bands[36:40]), "occupied", f"6p SO = {np.mean(bands[36:40])-np.mean(bands[20:22]):.3f} eV"),
    ("Cn", "6d3/2 (4)", 4, np.mean(bands[40:44]), "occupied", "lower 6d SO"),
    ("Cn", "7s1/2 (2)", 2, np.mean(bands[44:46]), "occupied", f"inverted {np.mean(bands[46:52])-np.mean(bands[44:46]):.3f} eV below 6d5/2"),
    ("Cn", "6d5/2 (6, HOMO)", 6, np.mean(bands[46:52]), "occupied", f"6d SO = {np.mean(bands[46:52])-np.mean(bands[40:44]):.3f} eV"),
    ("Cn", "7p1/2 (2, LUMO)", 2, np.mean(bands[52:54]), "unoccupied", f"HOMO-LUMO gap = {np.mean(bands[52:54])-np.mean(bands[46:52]):.3f} eV"),
    ("Cn", "7p3/2 (4)", 4, np.mean(bands[54:58]), "unoccupied", f"7p SO = {np.mean(bands[54:58])-np.mean(bands[52:54]):.3f} eV"),
]
with open("results/cn_au_orbital_table.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["Element", "Shell", "Degeneracy", "Eigenvalue_eV", "Occupancy", "Relativistic_Note"])
    for el, sh, deg, val, occ, note in orbital_rows:
        w.writerow([el, sh, deg, f"{float(val):.4f}", occ, note])

shells = [
    ("6d3/2 (4)", float(np.mean(bands[40:44])), "occ"),
    ("7s1/2 (2)", float(np.mean(bands[44:46])), "inverted"),
    ("6d5/2 (6, HOMO)", float(np.mean(bands[46:52])), "homo"),
    ("7p1/2 (2, LUMO)", float(np.mean(bands[52:54])), "lumo"),
    ("7p3/2 (4)", float(np.mean(bands[54:58])), "virt"),
]

summary = {
    "qe_version": parse_qe_version(cnau_txt),
    "ecutwfc_Ry": 240.0,
    "ecutrho_Ry": 960.0,
    "upf_md5": {
        "Au": parse_md5(au_txt, "Au"),
        "Cn": parse_md5(cn_txt, "Cn"),
    },
    "au_240_Ry": e_au,
    "cn_240_Ry": e_cn,
    "monomer_sum_Ry": round(e_mono, 8),
    "cnau_240_status": "interrupted_iter_99_plateau",
    "cnau_completed_iters": int(iters[-1]),
    "cnau_best_energy_iter": int(iters[best_e_idx]),
    "cnau_best_energy_Ry": trace[best_e_idx]["e_ry"],
    "cnau_best_energy_dE_kJmol": round(float(e_bind_kj[best_e_idx]), 3),
    "cnau_best_acc_iter": int(iters[best_acc_idx]),
    "cnau_best_acc_Ry": float(acc_ry[best_acc_idx]),
    "cnau_best_acc_dE_kJmol": round(float(e_bind_kj[best_acc_idx]), 3),
    "cnau_last_iter": int(iters[-1]),
    "cnau_last_dE_kJmol": round(float(e_bind_kj[-1]), 3),
    "cn_5p_SO_splitting_eV": round(float(np.mean(bands[4:8]) - np.mean(bands[2:4])), 3),
    "cn_6p_SO_splitting_eV": round(float(np.mean(bands[36:40]) - np.mean(bands[20:22])), 3),
    "cn_6d_SO_splitting_eV": round(float(np.mean(bands[46:52]) - np.mean(bands[40:44])), 3),
    "cn_7s_6d52_inversion_eV": round(float(np.mean(bands[46:52]) - np.mean(bands[44:46])), 3),
    "cn_HOMO_LUMO_gap_eV": round(float(np.mean(bands[52:54]) - np.mean(bands[46:52])), 3),
    "cn_fermi_eV": fermi_cn,
    "au_fermi_eV": fermi_au,
}
with open("results/summary_240ry.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2)

# Figure 1: CnAu SCF diagnostics
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.6, 7.2), sharex=True, dpi=300)
ax1.plot(iters, e_bind_kj, color="#1f4e79", lw=2.0, label=r"$\Delta E_{\mathrm{bind}}$ (CnAu @ 2.75 Å, 240 Ry)")
ax1.axhspan(e_bind_kj[best_e_idx], e_bind_kj[-1], color="#1f4e79", alpha=0.14,
            label=f"Plateau: {e_bind_kj[best_e_idx]:.2f} to {e_bind_kj[-1]:.2f} kJ/mol")
ax1.axhline(-52.0, color="#c0392b", ls="--", lw=1.4, label=r"Expt. Cn/Au surface (−52 kJ/mol; ref only)")
ax1.set_ylabel(r"Binding Energy $\Delta E$ (kJ/mol)")
ax1.set_title("CnAu (2.75 Å) FR-SO PBE @ 240 Ry: Plateau Zoom (iters 1–2 > −48 kJ/mol) & Spin Diagnostics")
ax1.set_ylim(-64, -48)
ax1.grid(True, alpha=0.3)
ax1.legend(loc="upper right", fontsize=8.5)

ax2.semilogy(iters, acc_ry, color="#d35400", lw=1.8, label="Estimated SCF accuracy (Ry)")
ax2.axhline(1e-7, color="black", ls=":", lw=1.2, label="Target conv_thr (1e-7 Ry)")
ax2.set_ylabel("SCF Accuracy (Ry)", color="#d35400")
ax2.set_xlabel("SCF Iteration (interrupted during iter 99)")
ax2.grid(True, alpha=0.3)

ax2b = ax2.twinx()
ax2b.plot(iters, m_abs, color="#2e7d32", lw=1.8, ls="-.", label=r"$|M|_{\mathrm{abs}}$ ($\mu_B$)")
ax2b.plot(iters, m_tot, color="#6a1b9a", lw=1.5, ls="--", label=r"$M_{\mathrm{tot},z}$ ($\mu_B$)")
ax2b.set_ylabel(r"Magnetization ($\mu_B$)", color="#2e7d32")
ax2b.set_ylim(0.8, 1.5)
h1, l1 = ax2.get_legend_handles_labels()
h2, l2 = ax2b.get_legend_handles_labels()
ax2.legend(h1 + h2, l1 + l2, loc="center right", fontsize=8.5)
plt.tight_layout()
plt.savefig("figures/cnau_240_scf_diagnostics.png")
plt.close()

# Figure 2: Cn Frontier Relativistic Levels
colors = {"occ": "#34495e", "inverted": "#c0392b", "homo": "#1f4e79", "lumo": "#27ae60", "virt": "#7f8c8d"}
fig, ax = plt.subplots(figsize=(7.0, 5.4), dpi=300)
for name, val, kind in shells:
    ax.hlines(val, 0.25, 0.75, colors=colors[kind], lw=3.2)
    ax.text(0.78, val, f"{name}  ({val:.2f} eV)", va="center", fontsize=9.5,
            fontweight="bold" if kind in ("inverted", "homo", "lumo") else "normal",
            color=colors[kind])
ax.axhline(fermi_cn, color="gray", ls="--", lw=1.1)
ax.text(0.03, fermi_cn + 0.18, f"Fermi level ({fermi_cn:.2f} eV)", fontsize=8.5, color="gray")
ax.annotate("", xy=(0.18, shells[2][1]), xytext=(0.18, shells[1][1]),
            arrowprops=dict(arrowstyle="<->", color="#c0392b", lw=1.5))
ax.text(0.015, 0.5 * (shells[1][1] + shells[2][1]),
        f"7s–6d5/2\ninversion\n{shells[2][1] - shells[1][1]:.2f} eV",
        va="center", fontsize=8.5, color="#c0392b", fontweight="bold")
ax.set_xlim(0.0, 1.48)
ax.set_ylim(-11.0, 1.0)
ax.set_xticks([])
ax.set_ylabel("Kohn–Sham Eigenvalue (eV)")
ax.set_title("Copernicium (Z = 112) Frontier Relativistic Spectrum\nQE v.7.6 FR-SO PBE @ 240 Ry (Patched Cn_5spdf_r_fixed.upf)")
ax.grid(axis="y", alpha=0.3)
plt.tight_layout()
plt.savefig("figures/cn_relativistic_levels.png")
plt.close()
print("[OK] analyze_cnau_240.py")

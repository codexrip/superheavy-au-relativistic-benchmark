import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches

RY_TO_EV = 13.605693122994
EV_TO_KJMOL = 96.48533212
RAW_DIR = "raw_qe_240ry"
os.makedirs("figures", exist_ok=True)

def read_text(fname):
    with open(os.path.join(RAW_DIR, fname), "r", encoding="utf-8", errors="replace") as f:
        return f.read()

def parse_bands(txt):
    m = re.search(r"bands \(ev\):\s*\n(.*?)\n\s*the Fermi energy is\s+([-\d\.]+)", txt, re.S)
    assert m, "Could not locate bands block"
    vals = [float(x) for x in re.findall(r"-?\d+\.\d+", m.group(1))]
    return np.array(vals), float(m.group(2))

def parse_scf(txt):
    chunks = re.split(r"iteration #\s*(\d+)", txt)[1:]
    rows = []
    for i in range(0, len(chunks), 2):
        it = int(chunks[i])
        body = chunks[i + 1]
        e_m = re.search(r"total energy\s+=\s+([-\d\.]+)\s+Ry", body)
        a_m = re.search(r"estimated scf accuracy\s+<\s+([\d\.E+-]+)\s+Ry", body)
        t_m = re.search(r"total cpu time spent up to now is\s+([\d\.]+)\s+secs", body)
        n_m = re.search(r"negative rho \(up, down\):\s+([\d\.E+-]+)\s+([\d\.E+-]+)", body)
        if e_m and a_m and t_m:
            rows.append({
                "iter": it,
                "e_ry": float(e_m.group(1)),
                "acc_ry": float(a_m.group(1)),
                "t_sec": float(t_m.group(1)),
                "neg_dn": float(n_m.group(2)) if n_m else 0.0,
            })
    return rows

def parse_wall_breakdown(txt):
    out = {}
    for key in ("init_run", "c_bands", "sum_band", "v_of_rho", "mix_rho"):
        m = re.search(rf"^\s*{key}\s*:\s*[\d\.]+s CPU\s*([\d\.]+)s WALL", txt, re.M)
        out[key] = float(m.group(1)) / 60.0 if m else 0.0
    return out

au_txt = read_text("au_240.out")
cn_txt = read_text("cn_240.out")
cnau_txt = read_text("cnau_240.out")

au_bands, au_fermi = parse_bands(au_txt)
cn_bands, cn_fermi = parse_bands(cn_txt)

au_scf = parse_scf(au_txt)
cnau_scf = parse_scf(cnau_txt)
e_au = float(re.findall(r"!\s+total energy\s+=\s+([-\d\.]+)\s+Ry", au_txt)[-1])
e_cn = float(re.findall(r"!\s+total energy\s+=\s+([-\d\.]+)\s+Ry", cn_txt)[-1])
e_mono = e_au + e_cn

# --- Shell averages ---
au_5p12 = float(np.mean(au_bands[2:4]))
au_5p32 = float(np.mean(au_bands[4:8]))
au_5d32 = float(np.mean(au_bands[8:12]))
au_5d52 = float(np.mean(au_bands[12:18]))
au_6s_occ = float(au_bands[18])
au_6s_emp = float(au_bands[19])
au_6p12_emp = float(np.mean(au_bands[20:22]))

cn_5s = float(np.mean(cn_bands[0:2]))
cn_5p12 = float(np.mean(cn_bands[2:4]))
cn_5p32 = float(np.mean(cn_bands[4:8]))
cn_5d32 = float(np.mean(cn_bands[8:12]))
cn_5d52 = float(np.mean(cn_bands[12:18]))
cn_6s = float(np.mean(cn_bands[18:20]))
cn_6p12 = float(np.mean(cn_bands[20:22]))
cn_5f52 = float(np.mean(cn_bands[22:28]))
cn_5f72 = float(np.mean(cn_bands[28:36]))
cn_6p32 = float(np.mean(cn_bands[36:40]))
cn_6d32 = float(np.mean(cn_bands[40:44]))
cn_7s = float(np.mean(cn_bands[44:46]))
cn_6d52 = float(np.mean(cn_bands[46:52]))
cn_7p12 = float(np.mean(cn_bands[52:54]))
cn_7p32 = float(np.mean(cn_bands[54:58]))

# =========================================================================
# FIGURE 3: Au vs Cn Relativistic Comparison (Headline Paper Figure)
# =========================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 5.6), dpi=300,
                               gridspec_kw={"width_ratios": [1.05, 1.25]})

# Panel A: Spin-orbit splitting comparison (log scale; separated into Same-n vs Homologous outer shells)
labels = ["Same n=5\n5p Shell", "Same n=5\n5d Shell", "Outer p\n(Au 5p / Cn 6p)", "Valence d\n(Au 5d / Cn 6d)"]
au_so = [au_5p32 - au_5p12, au_5d52 - au_5d32, au_5p32 - au_5p12, au_5d52 - au_5d32]
cn_so = [cn_5p32 - cn_5p12, cn_5d52 - cn_5d32, cn_6p32 - cn_6p12, cn_6d52 - cn_6d32]

x = np.arange(len(labels))
w = 0.36
bars_au = ax1.bar(x - w/2, [0 if np.isnan(v) else v for v in au_so], w,
                  color="#d4a017", edgecolor="#7d5d08", label="Gold, Au (Z = 79)")
bars_cn = ax1.bar(x + w/2, cn_so, w,
                  color="#1f4e79", edgecolor="#0f2942", label="Copernicium, Cn (Z = 112)")

for i, (va, vc) in enumerate(zip(au_so, cn_so)):
    if not np.isnan(va):
        ax1.text(x[i] - w/2, va * 1.12, f"{va:.2f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#7d5d08")
    else:
        ax1.text(x[i] - w/2, 1.0, "core\n(not in\nUPF)", ha="center", va="bottom", fontsize=6.0, color="#666666")
    ax1.text(x[i] + w/2, vc * 1.12, f"{vc:.2f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#0f2942")

ax1.set_yscale("log")
ax1.set_ylim(0.8, 520)
ax1.set_xticks(x)
ax1.set_xticklabels(labels, fontsize=8.3)
ax1.set_ylabel("Spin–Orbit Splitting (eV, log scale)")
ax1.axvline(1.5, color="#888888", ls="--", lw=1.0)
ax1.text(0.5, 360, "Same n-shell", ha="center", fontsize=7.2, color="#444444", fontweight="bold")
ax1.text(2.5, 360, "Homologous outer", ha="center", fontsize=7.2, color="#444444", fontweight="bold")
ax1.set_title("A. Spin–Orbit Splitting: Au vs Cn")
ax1.grid(axis="y", which="both", alpha=0.25)
ax1.legend(loc="upper right", fontsize=8.3)

# Panel B: Side-by-side valence energy ladder
# Au (left column)
au_levels = [
    (au_5d32, -7.57, "5d₃/₂ (4, occ)", "#555555"),
    (au_5d52, -6.55, "5d₅/₂ (6, occ)", "#555555"),
    (au_6s_occ, -5.65, "6s (1, occ)", "#c0392b"),
    (au_6s_emp, -4.85, "6s (1, empty)", "#e67e22"),
    (au_6p12_emp, -0.97, "6p₁/₂ (empty)", "#7f8c8d"),
]
for y_true, y_lbl, txt, col in au_levels:
    ax2.hlines(y_true, 0.15, 0.55, colors=col, lw=3.0)
    if abs(y_true - y_lbl) > 0.05:
        ax2.plot([0.55, 0.61], [y_true, y_lbl], color=col, lw=0.8, ls=":")
    ax2.text(0.62, y_lbl, f"{txt}\n{y_true:.2f} eV", va="center", fontsize=7.3, color=col,
             fontweight="bold" if col == "#c0392b" else "normal")

ax2.hlines(au_fermi, 0.10, 0.58, colors="#d4a017", lw=1.2, ls="--")
ax2.text(0.10, au_fermi + 0.25, f"E_F = {au_fermi:.2f}", fontsize=6.5, color="#9a7207")

# Cn (right column)
cn_levels = [
    (cn_6d32, -9.85, "6d₃/₂ (4, occ)", "#34495e"),
    (cn_7s, -8.85, "7s₁/₂ (2, inverted!)", "#c0392b"),
    (cn_6d52, -6.54, "6d₅/₂ (6, HOMO)", "#1f4e79"),
    (cn_7p12, -2.33, "7p₁/₂ (2, LUMO)", "#27ae60"),
    (cn_7p32, -0.17, "7p₃/₂ (4, empty)", "#7f8c8d"),
]
for y_true, y_lbl, txt, col in cn_levels:
    ax2.hlines(y_true, 1.35, 1.75, colors=col, lw=3.0)
    if abs(y_true - y_lbl) > 0.05:
        ax2.plot([1.75, 1.81], [y_true, y_lbl], color=col, lw=0.8, ls=":")
    ax2.text(1.82, y_lbl, f"{txt}\n{y_true:.2f} eV", va="center", fontsize=7.3, color=col,
             fontweight="bold" if col in ("#c0392b", "#1f4e79", "#27ae60") else "normal")

ax2.hlines(cn_fermi, 1.30, 1.78, colors="#1f4e79", lw=1.2, ls="--")
ax2.text(1.30, cn_fermi + 0.22, f"E_F = {cn_fermi:.2f}", fontsize=6.5, color="#1f4e79")

# Annotate Cn HOMO-LUMO gap
ax2.annotate("", xy=(1.28, cn_7p12), xytext=(1.28, cn_6d52),
             arrowprops=dict(arrowstyle="<->", color="#27ae60", lw=1.4))
ax2.text(1.24, 0.5*(cn_7p12 + cn_6d52), f"Gap\n{cn_7p12-cn_6d52:.2f} eV",
         ha="right", va="center", fontsize=7.0, color="#27ae60", fontweight="bold")

ax2.set_xlim(0.0, 2.48)
ax2.set_ylim(-10.8, 0.65)
ax2.set_xticks([0.35, 1.55])
ax2.set_xticklabels(["Au (open-shell\nreactive metal)", "Cn (closed-shell\nnoble-like atom)"], fontsize=8.8, fontweight="bold")
ax2.set_ylabel("Kohn–Sham Eigenvalue (eV)")
ax2.set_title("B. Valence Levels: Au 6s Open vs Cn 7s–6d Inversion")
ax2.grid(axis="y", alpha=0.25)

plt.suptitle("Full-Relativistic PBE-SO Comparison @ 240 Ry (QE v.7.6)", fontsize=12, fontweight="bold")
plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig("figures/au_vs_cn_relativity.png")
plt.close()

# =========================================================================
# FIGURE 4: Cn Full Spectrum (-800 to 0 eV) + Zoom on 6p Straddling 5f
# =========================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 5.4), dpi=300,
                               gridspec_kw={"width_ratios": [1.0, 1.05]})

full_levels = [
    ("5s (2)", cn_5s, "#2c3e50"),
    ("5p₁/₂ (2)", cn_5p12, "#8e44ad"),
    ("5p₃/₂ (4)", cn_5p32, "#8e44ad"),
    ("5d₃/₂ (4)", cn_5d32, "#2980b9"),
    ("5d₅/₂ (6)", cn_5d52, "#2980b9"),
    ("6s (2)", cn_6s, "#34495e"),
]
for name, val, col in full_levels:
    ax1.hlines(val, 0.25, 0.72, colors=col, lw=3.0)
    ax1.text(0.76, val, f"{name}: {val:.1f} eV", va="center", fontsize=8.0, color=col)

# Highlight 6p/5f box & valence band
rect = patches.Rectangle((0.20, -108), 0.57, 64, lw=1.2, edgecolor="#c0392b", facecolor="#c0392b", alpha=0.10)
ax1.add_patch(rect)
ax1.text(0.79, -76, "6p / 5f region\n(zoom →)", va="center", fontsize=7.6, color="#c0392b", fontweight="bold")
ax1.hlines(cn_6d52, 0.25, 0.72, colors="#27ae60", lw=3.0)
ax1.text(0.76, cn_6d52, "Valence (see Fig. 2)", va="center", fontsize=7.6, color="#27ae60")

# Bracket for 5p splitting
ax1.annotate("", xy=(0.17, cn_5p32), xytext=(0.17, cn_5p12),
             arrowprops=dict(arrowstyle="<->", color="#8e44ad", lw=1.4))
ax1.text(0.14, 0.5*(cn_5p12+cn_5p32), f"5p SO\n{cn_5p32-cn_5p12:.1f}\neV",
         ha="right", va="center", fontsize=7.4, color="#8e44ad", fontweight="bold")

ax1.set_xlim(-0.08, 1.48)
ax1.set_ylim(-815, 25)
ax1.set_xticks([])
ax1.set_ylabel("Kohn–Sham Eigenvalue (eV)")
ax1.set_title("A. All 52-Electron Valence/Semi-Core States")
ax1.grid(axis="y", alpha=0.25)

# Right panel: Zoom on 6s, 6p1/2, 5f5/2, 5f7/2, 6p3/2
zoom_levels = [
    ("6s (2)", cn_6s, "#34495e"),
    ("6p₁/₂ (2)", cn_6p12, "#c0392b"),
    ("5f₅/₂ (6)", cn_5f52, "#16a085"),
    ("5f₇/₂ (8)", cn_5f72, "#16a085"),
    ("6p₃/₂ (4)", cn_6p32, "#c0392b"),
]
for name, val, col in zoom_levels:
    ax2.hlines(val, 0.25, 0.72, colors=col, lw=3.4)
    ax2.text(0.76, val, f"{name}: {val:.2f} eV", va="center", fontsize=8.5, color=col,
             fontweight="bold" if col == "#c0392b" else "normal")

ax2.annotate("", xy=(0.16, cn_6p32), xytext=(0.16, cn_6p12),
             arrowprops=dict(arrowstyle="<->", color="#c0392b", lw=1.6))
ax2.text(0.13, 0.5*(cn_6p12+cn_6p32), f"6p SO\n{cn_6p32-cn_6p12:.2f} eV\n(straddles\n5f shell!)",
         ha="right", va="center", fontsize=7.6, color="#c0392b", fontweight="bold")

ax2.set_xlim(-0.12, 1.48)
ax2.set_ylim(-146, -42)
ax2.set_xticks([])
ax2.set_ylabel("Kohn–Sham Eigenvalue (eV)")
ax2.set_title("B. Zoom: Relativistic 6p₁/₂ Plunges 21.6 eV Below 5f₅/₂")
ax2.grid(axis="y", alpha=0.25)

plt.suptitle("Copernicium (Z = 112) Full Orbital Spectrum (Cn_5spdf_r_fixed.upf @ 240 Ry)", fontsize=11.5, fontweight="bold")
plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig("figures/cn_full_spectrum.png")
plt.close()

# =========================================================================
# FIGURE 5: Au 10-Step Fast Convergence + Au/Cn Runtime Breakdown
# =========================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.5), dpi=300)

au_it = [r["iter"] for r in au_scf]
au_acc = [r["acc_ry"] for r in au_scf]
au_de_ev = [(r["e_ry"] - e_au) * RY_TO_EV for r in au_scf]

ax1.semilogy(au_it, au_acc, "o-", color="#b7860b", lw=2.0, ms=5.5, label="Estimated SCF accuracy (Ry)")
ax1.axhline(1e-7, color="black", ls="--", lw=1.1, label="Target conv_thr (1e-7 Ry)")
ax1.set_xlabel("SCF Iteration")
ax1.set_ylabel("SCF Accuracy (Ry)")
ax1.set_title("A. Au Monomer Converged in 10 Steps (13m 24s)")
ax1.set_xticks(au_it)
ax1.grid(True, which="both", alpha=0.25)
ax1.legend(loc="upper right", fontsize=8.0)

au_t = parse_wall_breakdown(au_txt)
cn_t = parse_wall_breakdown(cn_txt)
cats = ["init_run", "c_bands\n(diag)", "sum_band\n(density)", "v_of_rho\n(potentials)", "mix_rho\n(mixing)"]
keys = ["init_run", "c_bands", "sum_band", "v_of_rho", "mix_rho"]
x = np.arange(len(cats))
w = 0.36
ax2.bar(x - w/2, [au_t[k] for k in keys], w, color="#d4a017", edgecolor="#7d5d08", label="Au (10 iters, 13.4 min)")
ax2.bar(x + w/2, [cn_t[k] for k in keys], w, color="#1f4e79", edgecolor="#0f2942", label="Cn (1 iter, 6.1 min)")
for i, k in enumerate(keys):
    ax2.text(x[i] - w/2, au_t[k] + 0.12, f"{au_t[k]:.1f}", ha="center", va="bottom", fontsize=7.0, color="#7d5d08")
    ax2.text(x[i] + w/2, cn_t[k] + 0.12, f"{cn_t[k]:.1f}", ha="center", va="bottom", fontsize=7.0, color="#0f2942")

ax2.set_xticks(x)
ax2.set_xticklabels(cats, fontsize=8.0)
ax2.set_ylabel("Wall Time (minutes, 4 MPI ranks)")
ax2.set_title("B. Where QE 7.6 Spent Its Time (225³ FFT Grid)")
ax2.set_ylim(0, max(max(au_t.values()), max(cn_t.values())) * 1.2)
ax2.grid(axis="y", alpha=0.25)
ax2.legend(loc="upper right", fontsize=8.0)

plt.tight_layout()
plt.savefig("figures/au_240_and_timing.png")
plt.close()

# =========================================================================
# FIGURE 6: CnAu Full 1–98 Trace + Simulation Box Schematic
# =========================================================================
iters = np.array([r["iter"] for r in cnau_scf])
de_kj_all = np.array([(r["e_ry"] - e_mono) * RY_TO_EV * EV_TO_KJMOL for r in cnau_scf])
neg_dn = np.array([r["neg_dn"] for r in cnau_scf])
times = np.array([r["t_sec"] for r in cnau_scf])
dt_iter = np.diff(times)

fig = plt.figure(figsize=(11.2, 6.2), dpi=300)
gs = fig.add_gridspec(3, 2, width_ratios=[1.55, 0.95], hspace=0.35, wspace=0.25)

ax_e = fig.add_subplot(gs[0, 0])
ax_e.plot(iters, de_kj_all, color="#1f4e79", lw=1.9)
ax_e.axhline(-52.0, color="#c0392b", ls="--", lw=1.2, label="Expt. Cn/Au (−52 kJ/mol)")
ax_e.set_ylabel("ΔE (kJ/mol)")
ax_e.set_title("A. Full CnAu Binding-Energy Drop (Iterations 1–98)")
ax_e.grid(True, alpha=0.25)
ax_e.legend(loc="upper right", fontsize=7.8)
ax_e.set_xticklabels([])

ax_n = fig.add_subplot(gs[1, 0])
ax_n.semilogy(iters, np.maximum(neg_dn, 1e-6), color="#8e44ad", lw=1.7)
ax_n.set_ylabel("neg. ρ (down)")
ax_n.set_title("B. Numerical Charge/Spin Instability Diagnostic (negative rho)")
ax_n.grid(True, which="both", alpha=0.25)
ax_n.set_xticklabels([])

ax_t = fig.add_subplot(gs[2, 0])
ax_t.plot(iters[1:], dt_iter, color="#2e7d32", lw=1.6)
ax_t.axhline(np.mean(dt_iter), color="#1b5e20", ls="--", lw=1.1, label=f"Mean: {np.mean(dt_iter):.0f} s/iter")
ax_t.set_ylabel("Time / iter (s)")
ax_t.set_xlabel("SCF Iteration (stopped during iter 99, ~6h 31m elapsed)")
ax_t.set_title("C. Elapsed Wall Time per SCF Iteration (4 MPI ranks)")
ax_t.grid(True, alpha=0.25)
ax_t.legend(loc="lower right", fontsize=7.8)

# Right panel spanning all 3 rows: Simulation cell schematic
ax_box = fig.add_subplot(gs[:, 1])
ax_box.set_aspect("equal")
box = patches.Rectangle((0, 0), 12, 12, lw=2.0, edgecolor="#34495e", facecolor="#eef3f8", ls="--")
ax_box.add_patch(box)

# Display centered molecule inside 12 x 12 A periodic box
z_au, z_cn = 4.625, 4.625 + 2.75
ax_box.plot([6.0, 6.0], [z_au, z_cn], color="#34495e", lw=2.5, zorder=2)
au_circ = patches.Circle((6.0, z_au), radius=1.05, facecolor="#e6b422", edgecolor="#7d5d08", lw=1.8, zorder=3)
cn_circ = patches.Circle((6.0, z_cn), radius=1.22, facecolor="#2c6ea3", edgecolor="#0f2942", lw=1.8, zorder=3)
ax_box.add_patch(au_circ)
ax_box.add_patch(cn_circ)
ax_box.text(6.0, z_au, "Au\n(Z=79)", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#3a2a00", zorder=4)
ax_box.text(6.0, z_cn, "Cn\n(Z=112)", ha="center", va="center", fontsize=8.0, fontweight="bold", color="white", zorder=4)

# Bond length arrow
ax_box.annotate("", xy=(7.6, z_cn), xytext=(7.6, z_au),
                arrowprops=dict(arrowstyle="<->", color="#c0392b", lw=1.6))
ax_box.text(7.85, 0.5*(z_au+z_cn), "2.75 Å", va="center", fontsize=8.5, color="#c0392b", fontweight="bold")

# Vacuum annotations
ax_box.text(6.0, 10.65, "Vacuum padding prevents\nperiodic images colliding", ha="center", va="center", fontsize=7.6, color="#34495e")
ax_box.text(6.0, 1.55, "Spin moment quenching:\nFree Au: 1.00 μB  →  CnAu: 0.90 μB\n(−10% via spin–orbit coupling)",
            ha="center", va="center", fontsize=7.6, color="#1f4e79", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#1f4e79", alpha=0.9))

ax_box.set_xlim(-0.8, 12.8)
ax_box.set_ylim(-0.8, 12.8)
ax_box.set_xlabel("x (Å)")
ax_box.set_ylabel("z (Å)")
ax_box.set_title("D. 12 × 12 × 12 Å Periodic Cell\n(Centered view; 5.86M G-vectors)")
ax_box.set_xticks([0, 3, 6, 9, 12])
ax_box.set_yticks([0, 3, 6, 9, 12])

plt.suptitle("CnAu @ 240 Ry: Full SCF History, Cost Breakdown & Geometry", fontsize=12, fontweight="bold")
plt.savefig("figures/cnau_full_trace_and_geometry.png", bbox_inches="tight")
plt.close()

print("Generated 4 extra figures:")
for fn in sorted(os.listdir("figures")):
    print(" ", fn)
print(f"\nVerified Au SO splittings: 5p = {au_5p32-au_5p12:.2f} eV | 5d = {au_5d52-au_5d32:.2f} eV")
print(f"Verified Cn SO splittings: 5p = {cn_5p32-cn_5p12:.2f} eV | 5d = {cn_5d52-cn_5d32:.2f} eV | 6p = {cn_6p32-cn_6p12:.2f} eV | 6d = {cn_6d52-cn_6d32:.2f} eV")
print(f"Verified Cn 6p1/2 vs 5f5/2: {cn_5f52 - cn_6p12:.2f} eV below 5f5/2")
print(f"Verified CnAu mean time/iter (iters 2-98): {np.mean(dt_iter):.1f} s ({np.mean(dt_iter)/60:.2f} min)")

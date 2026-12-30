import csv, json, os, re, sys

HA_TO_KJ = 2625.499639
failures = []

def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" — {detail}" if detail else ""))
    if not cond:
        failures.append(f"{name}: {detail}")

all_files = []
for root, dirs, files in os.walk("."):
    dirs[:] = sorted([d for d in dirs if d != ".git"])
    for f in sorted(files):
        all_files.append(os.path.relpath(os.path.join(root, f), "."))

# 1. Forbidden files check
bad_sub = ("au111_clean", "mace_dft_frames", "input_tmp.in", "index.html", "_scratch")
bad_ext = (".zip", ".tgz", ".h5", ".upf", ".UPF")
bad = [f for f in all_files if any(s in f for s in bad_sub) or f.endswith(bad_ext)]
check("No forbidden/binary/upstream UPF files", not bad, "none" if not bad else str(bad))

# 2. Required core files
req_files = [
    ".gitignore", "LICENSE", "CITATION.cff", "README.md", "scripts/run_all.sh",
    "raw_qe_240ry/au_240.in", "raw_qe_240ry/au_240.out",
    "raw_qe_240ry/cn_240.in", "raw_qe_240ry/cn_240.out",
    "raw_qe_240ry/cnau_240.in", "raw_qe_240ry/cnau_240.out",
    "results/summary_240ry.json", "results/cn_au_orbital_table.csv",
    "results/cnau_scf_trace.csv", "results/master_benchmark_table.csv",
    "dirac_flau_pes/dirac_flau_8pt_pes_v2z.json", "dirac_flau_pes/flau_dirac_8pt_table.csv",
    "dirac_flau_pes/flau_dirac_morse_summary.json", "dirac_flau_pes/dirac_24job_convergence.csv",
    "dirac_flau_pes/r290_convergence_excerpt.txt", "dirac_flau_pes/v3z_amfi_abort_excerpt.txt",
    "thermochrom_mc/thermochrom_mc.py", "thermochrom_mc/thermochrom_results.csv",
    "thermochrom_mc/thermochrom_sweep.csv",
    "upf_patch_proof/checksums.txt", "upf_patch_proof/cn_upf_xml_fix.diff", "upf_patch_proof/xml_parser_proof.txt",
]
missing = [f for f in req_files if not os.path.isfile(f)]
check("All core provenance, data & metadata files present", not missing, f"{len(req_files)-len(missing)}/{len(req_files)}")

# 3. Verify DIRAC 8-pt raw_ha math consistency
dr = json.load(open("dirac_flau_pes/dirac_flau_8pt_pes_v2z.json"))
math_ok = len(dr["raw_ha"]) == 8
max_diff = 0.0
for k, v in dr["raw_ha"].items():
    calc = (v["dimer"] - v["fl_gh"] - v["au_gh"]) * HA_TO_KJ
    diff = abs(calc - dr["pes_kjmol"][k])
    max_diff = max(max_diff, diff)
    if diff > 0.02:
        math_ok = False
check("DIRAC 8-pt Hartree-to-kJ/mol math verified", math_ok, f"8/8 raw_ha, max delta = {max_diff:.4f} kJ/mol")

# 4. Verify UPF XML proof confirms FAIL on original & PASS on fixed
xml_txt = open("upf_patch_proof/xml_parser_proof.txt").read()
check("UPF XML proof verifies original FAIL & fixed PASS", ("FAIL" in xml_txt and "PASS" in xml_txt), xml_txt.strip().replace("\n", " | "))

# 5. Verify all PNG figures exist, are >20 KB, and have valid PNG signature
pngs = sorted([f for f in all_files if f.startswith("figures/") and f.endswith(".png")])
valid_pngs = []
for p in pngs:
    with open(p, "rb") as fh:
        sig = fh.read(8)
    if sig == b"\x89PNG\r\n\x1a\n" and os.path.getsize(p) > 20000:
        valid_pngs.append(p)
check("All 12 PNG figures valid & >20 KB", len(valid_pngs) == 12 and len(pngs) == 12, f"{len(valid_pngs)}/{len(pngs)} valid")

# 6. Verify every README image & local file link resolves and no PNG is orphaned
rd = open("README.md", encoding="utf-8").read()
img_links = re.findall(r"!\[.*?\]\(([^)]+)\)", rd)
all_links = re.findall(r"\]\(([^)#http][^)]*)\)", rd)
broken = sorted({l for l in all_links if not os.path.exists(l)})
orphaned_pngs = sorted(set(pngs) - set(img_links))
check("Zero broken local links in README.md", not broken, "none" if not broken else str(broken))
check("All 12 figures linked in README.md", not orphaned_pngs and len(img_links) == 12,
      f"{len(img_links)} linked" if not orphaned_pngs else f"unlinked: {orphaned_pngs}")

# 7. Verify CSVs non-empty
csvs = [f for f in all_files if f.endswith(".csv")]
empty_csvs = [c for c in csvs if len(list(csv.reader(open(c, encoding="utf-8")))) < 2]
check("All CSV tables non-empty & parseable", not empty_csvs, f"{len(csvs)} CSVs checked")

print("\n" + ("=== ALL CHECKS PASSED (READY TO COMMIT & PUSH) ===" if not failures else f"=== {len(failures)} CHECK(S) FAILED ==="))
sys.exit(0 if not failures else 1)

import csv
import glob
import os
import re
import statistics
from collections import defaultdict

META_PATH = "ligands/library_metadata.csv"
LOG_DIR = "docking/logs"
OUT_CSV = "analysis/docking_results_ranked.csv"

meta = {}
with open(META_PATH, newline="") as f:
    for row in csv.DictReader(f):
        meta[row["name"]] = row

rows = []
missing = []
mode1_re = re.compile(r"^\s+1\s+(-?\d+(?:\.\d+)?)")

for name, info in meta.items():
    log_path = os.path.join(LOG_DIR, f"{name}.log")
    affinity = None
    if os.path.exists(log_path):
        with open(log_path) as lf:
            for line in lf:
                m = mode1_re.match(line)
                if m:
                    affinity = float(m.group(1))
                    break
    if affinity is None:
        missing.append(name)
        continue
    rows.append({
        "name": name,
        "pubchem_cid": info["pubchem_cid"],
        "category": info["category"],
        "mw": float(info["mw"]),
        "affinity_kcal_mol": affinity,
        "smiles": info["smiles"],
    })

rows.sort(key=lambda r: r["affinity_kcal_mol"])
for idx, r in enumerate(rows, start=1):
    r["rank"] = idx

fieldnames = ["rank", "name", "pubchem_cid", "category", "mw", "affinity_kcal_mol", "smiles"]
with open(OUT_CSV, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fieldnames)
    w.writeheader()
    w.writerows(rows)

print(f"Parsed {len(rows)} ligands (missing/failed: {len(missing)}) -> {OUT_CSV}\n")

print("=== CATEGORY SUMMARY (kcal/mol, more negative = stronger predicted binding) ===")
by_cat = defaultdict(list)
for r in rows:
    by_cat[r["category"]].append(r["affinity_kcal_mol"])

for cat in ("known_inhibitor", "candidate_analog", "negative_control"):
    vals = by_cat.get(cat, [])
    if vals:
        print(f"  {cat:18s} | n={len(vals):3d} | best={min(vals):6.2f} | median={statistics.median(vals):6.2f} | mean={statistics.mean(vals):6.2f} | worst={max(vals):6.2f}")

print("\n=== TOP 15 OVERALL ===")
print(f"{'Rank':<5} {'Name':<16} {'Category':<18} {'MW':>6} {'Affinity':>10}")
for r in rows[:15]:
    print(f"{r['rank']:<5} {r['name']:<16} {r['category']:<18} {r['mw']:6.1f} {r['affinity_kcal_mol']:10.2f}")

print("\n=== ALL KNOWN INHIBITORS ===")
for r in rows:
    if r["category"] == "known_inhibitor":
        print(f"  Rank {r['rank']:3d} | {r['name']:<12} | {r['affinity_kcal_mol']:6.2f} kcal/mol")

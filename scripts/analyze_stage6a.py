import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from rdkit import Chem
from rdkit.Chem import Descriptors, Draw
from rdkit.Chem.Scaffolds import MurckoScaffold

IN_CSV = "analysis/docking_results_ranked.csv"
OUT_ENRICHED = "analysis/docking_results_enriched.csv"
OUT_SCAFFOLDS = "analysis/scaffold_summary.csv"
OUT_STATS = "analysis/stats_summary.txt"
FIG_DIR = "figures"

os.makedirs(FIG_DIR, exist_ok=True)
df = pd.read_csv(IN_CSV)

records = []
for _, row in df.iterrows():
    mol = Chem.MolFromSmiles(row["smiles"])
    if mol is None:
        print(f"WARN: Could not parse SMILES for {row['name']}")
        continue
    mw_rdkit = Descriptors.MolWt(mol)
    logp = Descriptors.MolLogP(mol)
    hbd = Descriptors.NumHDonors(mol)
    hba = Descriptors.NumHAcceptors(mol)
    tpsa = Descriptors.TPSA(mol)
    rotb = Descriptors.NumRotatableBonds(mol)
    ha = mol.GetNumHeavyAtoms()
    ro5_viol = int(mw_rdkit > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
    le = (-float(row["affinity_kcal_mol"]) / ha) if ha > 0 else np.nan
    scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    if not scaf:
        scaf = "[acyclic]"
    records.append({
        **row.to_dict(),
        "mw_rdkit": round(mw_rdkit, 2),
        "heavy_atoms": ha,
        "logp": round(logp, 2),
        "hbd": hbd,
        "hba": hba,
        "tpsa": round(tpsa, 2),
        "rot_bonds": rotb,
        "ro5_violations": ro5_viol,
        "ligand_efficiency": round(le, 3),
        "murcko_scaffold": scaf,
    })

edf = pd.DataFrame(records)
edf.to_csv(OUT_ENRICHED, index=False)

known = edf[edf["category"] == "known_inhibitor"]["affinity_kcal_mol"].tolist()
analogs = edf[edf["category"] == "candidate_analog"]
neg = edf[edf["category"] == "negative_control"]["affinity_kcal_mol"].tolist()

mwu = stats.mannwhitneyu(known, neg, alternative="two-sided")

n_pos, n_neg = len(known), len(neg)
wins = sum(1.0 for p in known for n in neg if p < n)
ties = sum(0.5 for p in known for n in neg if p == n)
roc_auc = (wins + ties) / (n_pos * n_neg)

def enrichment_factor(pos_scores, neg_scores, frac):
    combined = sorted([(s, 1) for s in pos_scores] + [(s, 0) for s in neg_scores], key=lambda x: x[0])
    total = len(combined)
    k = max(1, int(round(frac * total)))
    hits = sum(lbl for _, lbl in combined[:k])
    base_rate = len(pos_scores) / total
    return (hits / k) / base_rate, hits, k

ef_10, h_10, k_10 = enrichment_factor(known, neg, 0.10)
ef_25, h_25, k_25 = enrichment_factor(known, neg, 0.25)

sp_mw = stats.spearmanr(analogs["mw_rdkit"], analogs["affinity_kcal_mol"])
sp_ha = stats.spearmanr(analogs["heavy_atoms"], analogs["affinity_kcal_mol"])

scaf_df = (
    edf.groupby("murcko_scaffold", as_index=False)
    .agg(
        count=("name", "count"),
        best_affinity=("affinity_kcal_mol", "min"),
        median_affinity=("affinity_kcal_mol", "median"),
        categories=("category", lambda s: ",".join(sorted(set(s)))),
        top_compound=("name", lambda s: edf.loc[s.index].sort_values("affinity_kcal_mol").iloc[0]["name"]),
    )
    .sort_values(["count", "best_affinity"], ascending=[False, True])
    .reset_index(drop=True)
)
scaf_df.to_csv(OUT_SCAFFOLDS, index=False)

summary_lines = []
summary_lines.append("=== STAGE 6A QUANTITATIVE SUMMARY ===")
summary_lines.append(f"Total molecules analyzed: {len(edf)}")
summary_lines.append(f"  known_inhibitor:  n={n_pos}, median={np.median(known):.2f}, IQR=({np.percentile(known,25):.2f}, {np.percentile(known,75):.2f})")
summary_lines.append(f"  candidate_analog: n={len(analogs)}, median={analogs['affinity_kcal_mol'].median():.2f}, IQR=({analogs['affinity_kcal_mol'].quantile(0.25):.2f}, {analogs['affinity_kcal_mol'].quantile(0.75):.2f})")
summary_lines.append(f"  negative_control: n={n_neg}, median={np.median(neg):.2f}, IQR=({np.percentile(neg,25):.2f}, {np.percentile(neg,75):.2f})")
summary_lines.append("")
summary_lines.append("=== CONTROL BENCHMARK (known_inhibitor vs negative_control, n=27) ===")
summary_lines.append(f"Mann-Whitney U statistic: {mwu.statistic:.1f}")
summary_lines.append(f"Two-sided p-value:        {mwu.pvalue:.6e}")
summary_lines.append(f"ROC-AUC:                  {roc_auc:.4f}")
summary_lines.append(f"EF@10% (top {k_10}/27):       {ef_10:.2f}x ({h_10}/{n_pos} known inhibitors recovered)")
summary_lines.append(f"EF@25% (top {k_25}/27):       {ef_25:.2f}x ({h_25}/{n_pos} known inhibitors recovered)")
summary_lines.append("")
summary_lines.append("=== SIZE-BIAS CHECK (candidate_analog only, n=149) ===")
summary_lines.append(f"Spearman MW vs Affinity:          rho={sp_mw.statistic:.3f}, p={sp_mw.pvalue:.4e}")
summary_lines.append(f"Spearman HeavyAtoms vs Affinity:  rho={sp_ha.statistic:.3f}, p={sp_ha.pvalue:.4e}")
summary_lines.append("")
summary_lines.append("=== TOP 15 BY VINA AFFINITY (with RDKit descriptors & LE) ===")
hdr = f"{'Rk':>3} {'Name':<14} {'Cat':<10} {'Aff':>6} {'MW':>6} {'HA':>3} {'LE':>5} {'LogP':>5} {'TPSA':>6} {'HBD':>3} {'HBA':>3} {'RotB':>4} {'Ro5':>3}"
summary_lines.append(hdr)
for _, r in edf.head(15).iterrows():
    short_cat = {"known_inhibitor": "known", "candidate_analog": "analog", "negative_control": "neg"}[r["category"]]
    summary_lines.append(
        f"{int(r['rank']):>3} {r['name']:<14} {short_cat:<10} {r['affinity_kcal_mol']:>6.2f} "
        f"{r['mw_rdkit']:>6.1f} {int(r['heavy_atoms']):>3} {r['ligand_efficiency']:>5.3f} "
        f"{r['logp']:>5.2f} {r['tpsa']:>6.1f} {int(r['hbd']):>3} {int(r['hba']):>3} "
        f"{int(r['rot_bonds']):>4} {int(r['ro5_violations']):>3}"
    )

summary_lines.append("")
summary_lines.append("=== ALL 7 KNOWN INHIBITORS (with RDKit descriptors & LE) ===")
summary_lines.append(hdr)
for _, r in edf[edf["category"] == "known_inhibitor"].iterrows():
    summary_lines.append(
        f"{int(r['rank']):>3} {r['name']:<14} {'known':<10} {r['affinity_kcal_mol']:>6.2f} "
        f"{r['mw_rdkit']:>6.1f} {int(r['heavy_atoms']):>3} {r['ligand_efficiency']:>5.3f} "
        f"{r['logp']:>5.2f} {r['tpsa']:>6.1f} {int(r['hbd']):>3} {int(r['hba']):>3} "
        f"{int(r['rot_bonds']):>4} {int(r['ro5_violations']):>3}"
    )

summary_lines.append("")
summary_lines.append("=== TOP 5 CANDIDATE ANALOGS BY LIGAND EFFICIENCY (LE, Ro5 <= 1) ===")
eff_pool = edf[(edf["category"] == "candidate_analog") & (edf["ro5_violations"] <= 1)].sort_values("ligand_efficiency", ascending=False).head(5)
summary_lines.append(hdr)
for _, r in eff_pool.iterrows():
    summary_lines.append(
        f"{int(r['rank']):>3} {r['name']:<14} {'analog':<10} {r['affinity_kcal_mol']:>6.2f} "
        f"{r['mw_rdkit']:>6.1f} {int(r['heavy_atoms']):>3} {r['ligand_efficiency']:>5.3f} "
        f"{r['logp']:>5.2f} {r['tpsa']:>6.1f} {int(r['hbd']):>3} {int(r['hba']):>3} "
        f"{int(r['rot_bonds']):>4} {int(r['ro5_violations']):>3}"
    )

summary_lines.append("")
summary_lines.append(f"=== BEMIS-MURCKO SCAFFOLD SUMMARY (total unique: {len(scaf_df)}) ===")
for i, r in scaf_df.head(10).iterrows():
    summary_lines.append(
        f"  #{i+1:2d} | n={int(r['count']):3d} | best={r['best_affinity']:6.2f} | med={r['median_affinity']:6.2f} "
        f"| top={r['top_compound']:<14} | cats={r['categories']} | {r['murcko_scaffold']}"
    )

report_text = "\n".join(summary_lines)
with open(OUT_STATS, "w") as f:
    f.write(report_text + "\n")
print(report_text)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

rng = np.random.default_rng(42)
cat_order = ["known_inhibitor", "candidate_analog", "negative_control"]
cat_labels = [f"Known\nInhibitors\n(n={n_pos})", f"Candidate\nAnalogs\n(n={len(analogs)})", f"Negative\nControls\n(n={n_neg})"]
cat_colors = {"known_inhibitor": "#0072B2", "candidate_analog": "#56B4E9", "negative_control": "#D55E00"}

fig, ax = plt.subplots(figsize=(7.5, 5.2), dpi=300)
data_list = [edf[edf["category"] == c]["affinity_kcal_mol"].values for c in cat_order]
bp = ax.boxplot(
    data_list,
    tick_labels=cat_labels,
    patch_artist=True,
    showfliers=False,
    widths=0.45,
    medianprops=dict(color="black", linewidth=1.8),
)
for patch, c in zip(bp["boxes"], cat_order):
    patch.set_facecolor(cat_colors[c])
    patch.set_alpha(0.35)
    patch.set_edgecolor(cat_colors[c])
    patch.set_linewidth(1.5)

for idx, (c, vals) in enumerate(zip(cat_order, data_list), start=1):
    jitter = rng.uniform(-0.15, 0.15, size=len(vals))
    ax.scatter(idx + jitter, vals, s=26, color=cat_colors[c], alpha=0.8, edgecolors="white", linewidth=0.3, zorder=3)

ax.set_ylabel("AutoDock Vina Affinity (kcal/mol)\n(more negative = stronger predicted binding)")
ax.set_title("Docking Score Distribution by Compound Category (PDB: 5J89, Chains C/D)")
ax.yaxis.grid(True, linestyle="--", alpha=0.4)
ax.set_axisbelow(True)
ax.text(
    0.98, 0.04,
    f"Known vs. Negative\nMann-Whitney p = {mwu.pvalue:.2e}\nROC-AUC = {roc_auc:.3f}",
    transform=ax.transAxes, ha="right", va="bottom",
    fontsize=9, bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="#cccccc")
)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig2_affinity_by_category.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

thresholds = sorted(set(known + neg))
fprs, tprs = [0.0], [0.0]
for t in thresholds:
    tp = sum(s <= t for s in known)
    fp = sum(s <= t for s in neg)
    tprs.append(tp / n_pos)
    fprs.append(fp / n_neg)

fig, ax = plt.subplots(figsize=(5.6, 5.2), dpi=300)
ax.plot(fprs, tprs, color="#0072B2", linewidth=2.4, label=f"Vina Control Benchmark (AUC = {roc_auc:.3f})")
ax.plot([0, 1], [0, 1], color="#888888", linestyle="--", linewidth=1.3, label="Random Classifier (AUC = 0.500)")
ax.set_xlabel("False Positive Rate (Negative Controls)")
ax.set_ylabel("True Positive Rate (Known PD-L1 Inhibitors)")
ax.set_title("ROC Enrichment: Known Inhibitors vs. Negative Controls")
ax.set_xlim(-0.02, 1.02)
ax.set_ylim(-0.02, 1.02)
ax.grid(True, linestyle="--", alpha=0.4)
ax.legend(loc="lower right", frameon=True)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig3_roc_enrichment.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

fig, ax = plt.subplots(figsize=(7.6, 5.2), dpi=300)
for c, lbl, marker, sz in [
    ("candidate_analog", f"Candidate Analogs (n={len(analogs)})", "o", 30),
    ("negative_control", f"Negative Controls (n={n_neg})", "s", 38),
    ("known_inhibitor", f"Known Inhibitors (n={n_pos})", "D", 55),
]:
    sub = edf[edf["category"] == c]
    ax.scatter(
        sub["mw_rdkit"], sub["affinity_kcal_mol"],
        c=cat_colors[c], marker=marker, s=sz, alpha=0.82,
        edgecolors="white", linewidth=0.4, label=lbl, zorder=4 if c == "known_inhibitor" else 3
    )

ax.axvline(500, color="#444444", linestyle=":", linewidth=1.4, label="Lipinski MW Limit (500 Da)")
top2 = analogs.head(2)
for _, r in top2.iterrows():
    ax.annotate(r["name"], (r["mw_rdkit"], r["affinity_kcal_mol"]), xytext=(6, -10), textcoords="offset points", fontsize=8)
bms8 = edf[edf["name"] == "BMS-8"]
for _, r in bms8.iterrows():
    ax.annotate("BMS-8", (r["mw_rdkit"], r["affinity_kcal_mol"]), xytext=(6, 4), textcoords="offset points", fontsize=8, fontweight="bold")

ax.set_xlabel("Molecular Weight (Da, RDKit)")
ax.set_ylabel("AutoDock Vina Affinity (kcal/mol)")
ax.set_title("Molecular Weight vs. Predicted Binding Affinity (Size-Bias Check)")
ax.grid(True, linestyle="--", alpha=0.4)
ax.legend(loc="upper right", fontsize=8.5, frameon=True)
ax.text(
    0.02, 0.04,
    f"Analogs Spearman: rho = {sp_mw.statistic:.3f} (p = {sp_mw.pvalue:.2e})",
    transform=ax.transAxes, ha="left", va="bottom",
    fontsize=8.5, bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#cccccc")
)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig4_mw_vs_affinity.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

try:
    selected_rows = list(analogs.head(6).to_dict("records"))
    for ref in ("BMS-8", "BMS-202"):
        sub = edf[edf["name"] == ref]
        if not sub.empty:
            selected_rows.append(sub.iloc[0].to_dict())
    mols = [Chem.MolFromSmiles(r["smiles"]) for r in selected_rows]
    legends = [f"{r['name']}\n{r['affinity_kcal_mol']:.2f} kcal/mol | LE={r['ligand_efficiency']:.2f}" for r in selected_rows]
    img = Draw.MolsToGridImage(mols, molsPerRow=4, subImgSize=(360, 270), legends=legends)
    out_p = os.path.join(FIG_DIR, "fig5_top_hits_2d.png")
    if isinstance(img, bytes):
        with open(out_p, "wb") as f:
            f.write(img)
    else:
        img.save(out_p)
    print(f"Saved {out_p}")
except Exception as e:
    print(f"WARN: Could not render fig5_top_hits_2d.png ({e})")

try:
    top_scaf = scaf_df[scaf_df["murcko_scaffold"] != "[acyclic]"].head(6)
    smols = []
    slegends = []
    for i, r in top_scaf.iterrows():
        m = Chem.MolFromSmiles(r["murcko_scaffold"])
        if m is not None:
            smols.append(m)
            slegends.append(f"n={int(r['count'])} | best {r['best_affinity']:.2f} kcal/mol\nTop: {r['top_compound']}")
    if smols:
        simg = Draw.MolsToGridImage(smols, molsPerRow=3, subImgSize=(380, 280), legends=slegends)
        out_sp = os.path.join(FIG_DIR, "fig6_murcko_scaffolds.png")
        if isinstance(simg, bytes):
            with open(out_sp, "wb") as f:
                f.write(simg)
        else:
            simg.save(out_sp)
        print(f"Saved {out_sp}")
except Exception as e:
    print(f"WARN: Could not render fig6_murcko_scaffolds.png ({e})")

print(f"\nSaved files:\n  {OUT_ENRICHED}\n  {OUT_SCAFFOLDS}\n  {OUT_STATS}")

import os
import re
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import AllChem

RECEPTOR_PDB = "receptor/5J89_CD_clean.pdb"
CRYSTAL_LIG = "receptor/bms202_crystal.pdb"
ENRICHED_CSV = "analysis/docking_results_enriched.csv"
POSE_DIR = "docking/poses"
COMPLEX_DIR = "analysis/complexes"
FIG_PATH = "figures/fig7_hotspot_heatmap.png"

os.makedirs(COMPLEX_DIR, exist_ok=True)
edf = pd.read_csv(ENRICHED_CSV)
meta = edf.set_index("name").to_dict("index")

TARGETS = [
    ("Crystal_BMS-202", "BMS-202", CRYSTAL_LIG),
    ("BMS-202",         "BMS-202", None),
    ("BMS-8",           "BMS-8",   None),
    ("CID_138632473",   "CID_138632473", None),
    ("CID_178310839",   "CID_178310839", None),
    ("CID_166629576",   "CID_166629576", None),
    ("CID_117941888",   "CID_117941888", None),
    ("CID_178309430",   "CID_178309430", None),
    ("CID_117942149",   "CID_117942149", None),
]

print("=== SCAFFOLDS OF PRIORITIZED CANDIDATES ===")
for label, key, _ in TARGETS:
    if label == "Crystal_BMS-202":
        continue
    r = meta[key]
    print(f"  {label:<15} | Rank {int(r['rank']):3d} | {r['affinity_kcal_mol']:6.2f} | LE={r['ligand_efficiency']:.3f} | Ro5={int(r['ro5_violations'])} | {r['murcko_scaffold']}")
print()

AROM_ATOMS = {
    "TYR": [("CG", "CD1", "CD2", "CE1", "CE2", "CZ")],
    "PHE": [("CG", "CD1", "CD2", "CE1", "CE2", "CZ")],
    "HIS": [("CG", "ND1", "CD2", "CE1", "NE2")],
    "TRP": [
        ("CG", "CD1", "NE1", "CE2", "CD2"),
        ("CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
    ],
}
HYDROPHOBIC_ELEMS = {"C", "F", "CL", "BR", "I", "S"}
POLAR_ELEMS = {"N", "O"}

def infer_element(raw_elem, atom_name):
    e = raw_elem.strip().upper()
    if e:
        return e
    letters = re.sub(r"[^A-Za-z]", "", atom_name.strip()).upper()
    if letters.startswith(("CL", "BR")):
        return letters[:2]
    return letters[:1] if letters else "C"

def parse_pdb_atoms(path, heavy_only=True):
    atoms = []
    with open(path) as f:
        for line in f:
            if line[:6] not in ("ATOM  ", "HETATM"):
                continue
            atom_name = line[12:16].strip()
            res_name = line[17:20].strip()
            chain = line[21].strip() or "?"
            try:
                res_seq = int(line[22:26].strip())
            except ValueError:
                continue
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            elem = infer_element(line[76:78], atom_name)
            if heavy_only and elem == "H":
                continue
            atoms.append({
                "atom_name": atom_name,
                "res_name": res_name,
                "chain": chain,
                "res_seq": res_seq,
                "coord": np.array([x, y, z], dtype=float),
                "elem": elem,
                "raw": line,
            })
    return atoms

def write_complex_pdb(rec_path, lig_path, out_path):
    rec_lines = []
    max_serial = 0
    with open(rec_path) as f:
        for line in f:
            tag = line[:6]
            if tag in ("ATOM  ", "HETATM"):
                rec_lines.append(line if line.endswith("\n") else line + "\n")
                try:
                    max_serial = max(max_serial, int(line[6:11].strip()))
                except ValueError:
                    pass
            elif tag.startswith("TER"):
                rec_lines.append("TER\n")
    if rec_lines and not rec_lines[-1].startswith("TER"):
        rec_lines.append("TER\n")

    lig_lines = []
    serial = max_serial + 1
    with open(lig_path) as f:
        for line in f:
            if line[:6] not in ("ATOM  ", "HETATM"):
                continue
            atom_name = line[12:16]
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            elem = infer_element(line[76:78], atom_name)
            elem_fmt = elem.capitalize() if len(elem) == 2 else elem
            lig_lines.append(
                f"HETATM{serial:5d} {atom_name:4s} LIG Z   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem_fmt:>2s}\n"
            )
            serial += 1

    with open(out_path, "w") as out:
        out.writelines(rec_lines)
        out.writelines(lig_lines)
        out.write("TER\nEND\n")

def get_receptor_rings(rec_atoms):
    by_res = {}
    for a in rec_atoms:
        if a["res_name"] in AROM_ATOMS:
            key = (a["chain"], a["res_seq"], a["res_name"])
            by_res.setdefault(key, {})[a["atom_name"]] = a["coord"]
    rings = []
    for (chain, rseq, rname), amap in by_res.items():
        for ring_def in AROM_ATOMS[rname]:
            if all(an in amap for an in ring_def):
                coords = np.array([amap[an] for an in ring_def])
                rings.append((chain, rseq, rname, coords.mean(axis=0)))
    return rings

def get_ligand_ring_centroids(lig_pdb, smiles):
    mol = Chem.MolFromPDBFile(lig_pdb, sanitize=True, removeHs=True)
    if mol is None or mol.GetNumConformers() == 0 or not any(a.GetIsAromatic() for a in mol.GetAtoms()):
        try:
            tmpl = Chem.MolFromSmiles(smiles)
            raw = Chem.MolFromPDBFile(lig_pdb, sanitize=False, removeHs=True)
            if tmpl is not None and raw is not None and raw.GetNumHeavyAtoms() == tmpl.GetNumHeavyAtoms():
                mol = AllChem.AssignBondOrdersFromTemplate(tmpl, raw)
                Chem.SanitizeMol(mol)
        except Exception:
            mol = None
    if mol is None or mol.GetNumConformers() == 0:
        return []
    conf = mol.GetConformer()
    centroids = []
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) in (5, 6) and all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            pts = np.array([list(conf.GetAtomPosition(i)) for i in ring])
            centroids.append(pts.mean(axis=0))
    return centroids

rec_atoms = parse_pdb_atoms(RECEPTOR_PDB, heavy_only=True)
rec_rings = get_receptor_rings(rec_atoms)

# Group receptor atoms by residue
rec_by_res = {}
for a in rec_atoms:
    key = (a["chain"], a["res_seq"], a["res_name"])
    rec_by_res.setdefault(key, []).append(a)

summary_rows = []
detail_rows = []
dist_matrix = {}
hbond_flags = {}
pi_flags = {}

for label, meta_key, fixed_pdb in TARGETS:
    if fixed_pdb is not None:
        lig_pdb = fixed_pdb
    else:
        pose_pdbqt = os.path.join(POSE_DIR, f"{meta_key}_out.pdbqt")
        lig_pdb = os.path.join(COMPLEX_DIR, f"{meta_key}_mode1.pdb")
        if not os.path.exists(pose_pdbqt):
            print(f"WARN: Missing {pose_pdbqt}, skipping {label}")
            continue
        subprocess.run(
            ["obabel", pose_pdbqt, "-f", "1", "-l", "1", "-O", lig_pdb],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
        )

    complex_pdb = os.path.join(COMPLEX_DIR, f"complex_{label}.pdb")
    write_complex_pdb(RECEPTOR_PDB, lig_pdb, complex_pdb)

    lig_atoms = parse_pdb_atoms(lig_pdb, heavy_only=True)
    lig_coords = np.array([a["coord"] for a in lig_atoms])
    lig_rings = get_ligand_ring_centroids(lig_pdb, meta[meta_key]["smiles"])

    # Aromatic centroid contacts (<= 5.5 A)
    pi_residues = set()
    for ch, rseq, rname, rcent in rec_rings:
        if lig_rings:
            dmin = min(np.linalg.norm(rcent - lc) for lc in lig_rings)
            if dmin <= 5.5:
                pi_residues.add((ch, rseq, rname))

    contact_res = []
    c_res, d_res = 0, 0
    hb_res, hydro_res = [], []
    dist_matrix[label] = {}
    hbond_flags[label] = set()
    pi_flags[label] = pi_residues

    for (ch, rseq, rname), ratoms in rec_by_res.items():
        rcoords = np.array([a["coord"] for a in ratoms])
        dmat = np.linalg.norm(rcoords[:, None, :] - lig_coords[None, :, :], axis=2)
        min_d = float(dmat.min())
        res_id = f"{ch}:{rname.capitalize()}{rseq}"
        if min_d <= 4.5:
            dist_matrix[label][res_id] = min_d
        if min_d <= 4.0:
            contact_res.append(res_id)
            if ch == "C":
                c_res += 1
            elif ch == "D":
                d_res += 1

            has_hb = False
            has_hydro = False
            min_hb = np.inf
            for ri, ra in enumerate(ratoms):
                for li, la in enumerate(lig_atoms):
                    d = float(dmat[ri, li])
                    if d <= 3.5 and ra["elem"] in POLAR_ELEMS and la["elem"] in POLAR_ELEMS:
                        has_hb = True
                        min_hb = min(min_hb, d)
                    if d <= 4.0 and ra["elem"] in HYDROPHOBIC_ELEMS and la["elem"] in HYDROPHOBIC_ELEMS:
                        has_hydro = True
            has_pi = (ch, rseq, rname) in pi_residues
            if has_hb:
                hb_res.append(f"{res_id}({min_hb:.2f}Å)")
                hbond_flags[label].add(res_id)
            if has_hydro:
                hydro_res.append(res_id)
            detail_rows.append({
                "compound": label,
                "residue": res_id,
                "chain": ch,
                "res_seq": rseq,
                "res_name": rname,
                "min_heavy_dist_A": round(min_d, 2),
                "putative_hbond_3.5A": has_hb,
                "hydrophobic_4.0A": has_hydro,
                "aromatic_centroid_5.5A": has_pi,
            })

    pi_list = sorted(f"{c}:{rn.capitalize()}{rs}" for c, rs, rn in pi_residues)
    aff = "X-ray" if label == "Crystal_BMS-202" else f"{meta[meta_key]['affinity_kcal_mol']:.2f}"
    summary_rows.append({
        "compound": label,
        "affinity_kcal_mol": aff,
        "total_contact_res_4A": len(contact_res),
        "chain_C_res": c_res,
        "chain_D_res": d_res,
        "putative_hbond_count": len(hb_res),
        "putative_hbonds": "; ".join(hb_res),
        "hydrophobic_res_count": len(hydro_res),
        "aromatic_stack_count": len(pi_list),
        "aromatic_stack_res": "; ".join(pi_list),
        "complex_pdb": complex_pdb,
    })

sum_df = pd.DataFrame(summary_rows)
det_df = pd.DataFrame(detail_rows)
sum_df.to_csv("analysis/interaction_summary.csv", index=False)
det_df.to_csv("analysis/interaction_details.csv", index=False)

print("=== AUTOMATED POCKET INTERACTION SUMMARY (heavy-atom cutoffs) ===")
for _, r in sum_df.iterrows():
    print(f"  {r['compound']:<15} | Aff={r['affinity_kcal_mol']:>6} | Contacts(≤4Å)={r['total_contact_res_4A']:2d} (C:{r['chain_C_res']:2d}, D:{r['chain_D_res']:2d}) | Put.H-bonds={r['putative_hbond_count']:2d} | Arom(≤5.5Å)={r['aromatic_stack_count']}")
    if r["putative_hbonds"]:
        print(f"      Putative H-bonds: {r['putative_hbonds']}")
    if r["aromatic_stack_res"]:
        print(f"      Aromatic rings:   {r['aromatic_stack_res']}")

# Jaccard overlap of contact residues (<= 4.0 A) vs Crystal BMS-202
if not det_df.empty and "Crystal_BMS-202" in det_df["compound"].values:
    cryst_set = set(det_df[det_df["compound"] == "Crystal_BMS-202"]["residue"])
    print(f"\n=== POCKET RESIDUE OVERLAP VS CRYSTAL BMS-202 ({len(cryst_set)} residues ≤ 4.0 Å) ===")
    for label, _, _ in TARGETS[1:]:
        s = set(det_df[det_df["compound"] == label]["residue"])
        if not s:
            continue
        inter = len(cryst_set & s)
        union = len(cryst_set | s)
        print(f"  {label:<15} | Shared: {inter:2d}/{len(cryst_set):2d} | Jaccard: {inter/union:.2f}")

# Build heatmap of consensus residues (<= 4.0 A in >= 1 compound)
if not det_df.empty:
    cols = (
        det_df[["residue", "chain", "res_seq"]]
        .drop_duplicates()
        .sort_values(["chain", "res_seq"])["residue"]
        .tolist()
    )
    row_labels = [t[0] for t in TARGETS if t[0] in dist_matrix]
    mat = np.full((len(row_labels), len(cols)), np.nan)
    for i, lbl in enumerate(row_labels):
        for j, res_id in enumerate(cols):
            if res_id in dist_matrix[lbl]:
                mat[i, j] = dist_matrix[lbl][res_id]

    fig_w = max(12.5, len(cols) * 0.52)
    fig, ax = plt.subplots(figsize=(fig_w, 5.6), dpi=300)
    cmap = plt.cm.viridis_r.copy()
    cmap.set_bad("#EFEFEF")
    masked = np.ma.masked_invalid(mat)
    im = ax.imshow(masked, cmap=cmap, vmin=2.5, vmax=4.5, aspect="auto")

    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=55, ha="right", fontsize=8)
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=9, fontweight="bold")

    # Chain divider line
    c_count = sum(1 for c in cols if c.startswith("C:"))
    if 0 < c_count < len(cols):
        ax.axvline(c_count - 0.5, color="black", linewidth=1.8, linestyle="--")

    # Annotate cells
    pi_id_map = {
        lbl: {f"{c}:{rn.capitalize()}{rs}" for c, rs, rn in pi_flags[lbl]}
        for lbl in row_labels
    }
    for i, lbl in enumerate(row_labels):
        for j, res_id in enumerate(cols):
            val = mat[i, j]
            if np.isnan(val):
                continue
            tag = ""
            if res_id in hbond_flags[lbl]:
                tag += "*"
            if res_id in pi_id_map[lbl]:
                tag += "π"
            txt_color = "white" if val < 3.45 else "black"
            ax.text(j, i, f"{val:.1f}{tag}", ha="center", va="center", fontsize=6.4, color=txt_color, fontweight="bold" if tag else "normal")

    cbar = fig.colorbar(im, ax=ax, pad=0.015, fraction=0.025)
    cbar.set_label("Min heavy-atom distance (Å)  [gray > 4.5 Å]", fontsize=9)
    ax.set_title("PD-L1 Dimer Pocket Contact Map (5J89, Chains C | D) — Mode 1 Poses vs. X-Ray BMS-202\n(* = putative polar contact ≤ 3.5 Å;  π = aromatic ring-centroid ≤ 5.5 Å)", fontsize=11, fontweight="bold", pad=10)
    fig.tight_layout()
    fig.savefig(FIG_PATH, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved {FIG_PATH}")

print("Saved complex PDBs -> analysis/complexes/")
print("Saved tables -> analysis/interaction_summary.csv & analysis/interaction_details.csv")

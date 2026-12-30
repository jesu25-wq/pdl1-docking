# Structure-Based Virtual Screening of Small-Molecule PD-L1 Dimerizers (PDB: 5J89)

![PD-L1 Dimer Pocket Overview](figures/fig1_dimer_glow.png)

A reproducible, end-to-end structure-based molecular docking and cheminformatics pipeline targeting the **human PD-L1 homodimer interface (PDB: `5J89`, Chains C/D)**. Small-molecule immune checkpoint inhibitors such as **BMS-202** block PD-1/PD-L1 signaling by inducing and stabilizing a symmetric PD-L1 dimer that occludes the PD-1 binding surface.

---

## Key Findings

* **Protocol Validation (`BMS-202` Redocking):** AutoDock Vina reproduced the experimental X-ray conformation well within the $\le 2.0\ \text{Å}$ benchmark (**Mode 3: $1.98\ \text{Å}$**; **Modes 8–9: $1.46\ \text{Å}$ and $1.44\ \text{Å}$**), confirming accurate conformational sampling. Mode 1 ($-11.08\ \text{kcal/mol}$, $3.57\ \text{Å}$) shifts the flexible solvent-exposed tail in the desolvated, pseudo-symmetric tunnel—highlighting a well-known rigid-receptor scoring limitation.
* **Control Benchmark Enrichment ($n = 27$):** All 7 known PD-L1 inhibitors (median **$-10.32\ \text{kcal/mol}$**, range $-12.10$ to $-9.81$) outscored all 20 unrelated negative-control drugs (median **$-7.43\ \text{kcal/mol}$**, range $-8.91$ to $-5.07$), yielding **Mann–Whitney $U = 0.0$ ($p = 2.25 \times 10^{-6}$)** and **ROC-AUC = $1.000$** ($\text{EF@10\%} = 3.86\times$, $\text{EF@25\%} = 3.86\times$).
* **Steric Crowding (Reversed Size Bias) in Rigid `5J89`:** Across the 149 structural analogs, molecular weight correlated **positively** with Vina score (Spearman $\rho = +0.325$, $p = 5.19 \times 10^{-5}$; heavy atoms $\rho = +0.301$, $p = 1.94 \times 10^{-4}$), meaning larger scaffolds scored modestly worse due to steric constraints inside the compact `BMS-202`-bound tunnel.
* **Prioritized Hits & Matched Molecular Pair:**
  * **Top Affinity Hit (`CID_138632473`, Rank 1):** $-12.45\ \text{kcal/mol}$ ($\text{LE} = 0.356$, $\text{MW} = 469.6\ \text{Da}$, 1 Lipinski violation), replacing the ether linker with a rigid alkene bridge while preserving the dual **`C:Tyr56` / `D:Tyr56`** aromatic clamp (22 pocket contacts $\le 4.0\ \text{Å}$).
  * **Drug-Like Matched Molecular Pair (`CID_166629576` vs. `CID_117941888`):** Both zero-Ro5-violation leads share a pyrrolidin-2-one headgroup and dual `Tyr56` engagement; removing the `-O-CH2-` linker in `CID_166629576` (Rank 6, **$-11.85\ \text{kcal/mol}$**, $\text{LE} = 0.395$) improves predicted affinity by $-0.18\ \text{kcal/mol}$ over `CID_117941888` (Rank 9, $-11.67\ \text{kcal/mol}$, $\text{LE} = 0.389$).
  * **Highest Ligand Efficiency Lead (`CID_117942149`, Rank 47):** $-10.87\ \text{kcal/mol}$ at only 24 heavy atoms (**$\text{LE} = 0.453$**, $\text{Ro5} = 0$), achieving the highest crystal-pocket residue overlap among all analogs (15/17 shared residues, **Jaccard = $0.79$**).

---

## Methods & Computational Protocol

| Component | Configuration |
| :--- | :--- |
| **Target Structure** | Human PD-L1 dimer (`PDB: 5J89`, Chains C & D), crystallographic waters removed |
| **Docking Engine** | AutoDock Vina `v1.2.7` (rigid receptor, `exhaustiveness = 16`, `seed = 42`) |
| **Search Box** | $26 \times 20 \times 24\ \text{Å}$ centered at $(14.974,\ 30.713,\ 187.813)$, spacing $0.375\ \text{Å}$ |
| **Ligand Preparation** | Open Babel `v3.1.0` (`--gen3d`, protonation at `pH 7.4`, `MMFF94` 500-step minimization, Gasteiger charges) |
| **Screening Library** | 176 compounds from PubChem (7 known inhibitors, 149 2D-similarity analogs [Tanimoto $\ge 85\%$], 20 negative-control drugs); 176/176 prepared and docked |
| **Cheminformatics & Stats** | Python `3.14`, RDKit, SciPy, pandas, Matplotlib, UCSF ChimeraX |

---

## Summary of Results

### 1. Category Benchmarks

| Category | $n$ | Best (kcal/mol) | Median (kcal/mol) | IQR (kcal/mol) | Worst (kcal/mol) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Known PD-L1 Inhibitors** | 7 | $-12.10$ | $-10.32$ | $(-10.67,\ -10.13)$ | $-9.81$ |
| **Candidate Analogs** | 149 | $-12.45$ | $-10.41$ | $(-10.98,\ -9.97)$ | $-7.37$ |
| **Negative Controls** | 20 | $-8.91$ | $-7.43$ | $(-7.99,\ -6.75)$ | $-5.07$ |

<p align="center">
  <img src="figures/fig2_affinity_by_category.png" width="49%" alt="Affinity by Category" />
  <img src="figures/fig3_roc_enrichment.png" width="49%" alt="ROC Enrichment" />
</p>

### 2. Prioritized Candidates & Reference Inhibitors

| Rank | Compound | Category | Affinity (kcal/mol) | MW (Da) | LE | LogP | TPSA (Å²) | Ro5 | Dual Tyr56 | Jaccard vs. Crystal |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | `CID_138632473` | Analog | $-12.45$ | 469.6 | 0.356 | 5.77 | 63.2 | 1 | Yes | 0.62 |
| 2 | `CID_178310839` | Analog | $-12.35$ | 483.6 | 0.343 | 5.30 | 92.7 | 1 | C only | 0.61 |
| 3 | `BMS-8` | Known | $-12.10$ | 494.4 | 0.378 | 6.44 | 49.8 | 1 | Yes | 0.75 |
| 6 | `CID_166629576` | Analog | $-11.85$ | 401.5 | 0.395 | 4.10 | 63.2 | 0 | Yes | 0.71 |
| 9 | `CID_117941888` | Analog | $-11.67$ | 401.5 | 0.389 | 4.00 | 63.2 | 0 | Yes | 0.70 |
| 47 | `CID_117942149` | Analog | $-10.87$ | 318.4 | 0.453 | 4.36 | 34.1 | 0 | Yes | 0.79 |
| 56 | `BMS-202` | Known | $-10.74$ | 419.5 | 0.346 | 3.87 | 72.5 | 0 | C only | 0.80 |

<p align="center">
  <img src="figures/fig4_mw_vs_affinity.png" width="49%" alt="MW vs Affinity Size-Bias Check" />
  <img src="figures/fig5_top_hits_2d.png" width="49%" alt="Top Hits 2D Structures" />
</p>

### 3. Bemis–Murcko Scaffolds & Pocket Hotspot Contacts

Clustering yielded **69 unique Bemis–Murcko scaffolds**. Compact biphenyl-methyl-pyridyloxy cores (Scaffold #1, $n = 27$, median $-10.74\ \text{kcal/mol}$) and direct aryl-pyridine cores (Scaffold #4, $n = 10$, median $-11.15\ \text{kcal/mol}$) systematically outperformed bulkier benzodioxane scaffolds (Scaffold #2, $n = 23$, median $-9.72\ \text{kcal/mol}$) in the rigid `5J89` pocket.

![Bemis-Murcko Scaffolds](figures/fig6_murcko_scaffolds.png)

![PD-L1 Dimer Pocket Hotspot Heatmap](figures/fig7_hotspot_heatmap.png)

![3D Pose Overlay of Top Hits vs. Crystal BMS-202](figures/fig8_top_hit_overlay.png)

---

## Limitations & Next Steps

1. **Rigid-Receptor Approximation:** Docking against a single static crystal conformation (`5J89`) penalizes larger clinical-like scaffolds (`BMS-1001`, `BMS-1166`, `INCB086550`) that require induced-fit pocket breathing. Ensemble docking or short molecular dynamics (MD) simulations + MM/GBSA rescoring are needed to rigorously rank flexible candidates.
2. **Desolvation & Control-Set Scope:** Crystallographic waters were stripped prior to docking, and the 20 negative controls are non-property-matched approved drugs (serving as a baseline sanity check rather than a property-matched DUD-E decoy benchmark).
3. **Experimental & Geometric Validation:** Distance-based putative polar contacts ($\le 3.5\ \text{Å}$) should be verified with directional H-bond/$\pi$-stacking geometry tools (e.g., PLIP on the complex PDBs in `analysis/complexes/`) prior to any wet-lab HTRF or SPR dimerization assay.

---

## Repository Structure

```text
pdl1-docking/
├── configs/        # AutoDock Vina grid box & search configuration
├── receptor/       # Cleaned 5J89 C/D dimer PDB/PDBQT and crystal BMS-202 pose
├── ligands/        # PubChem metadata CSV and SMILES library (176 compounds)
├── docking/        # Redocking log + all 176 batch docking text logs
├── analysis/       # Ranked CSVs, scaffold clusters, stats log, and 9 complex PDBs
├── figures/        # High-resolution publication plots and ChimeraX renders
├── scripts/        # End-to-end Python & Bash workflow scripts
└── requirements.txt
```

## Reproducing the Pipeline

```bash
# 1. Create Python environment and install dependencies
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 2. Rebuild ligand library & prepare 3D PDBQT files (requires Open Babel)
python3 scripts/build_library.py
bash scripts/prep_ligands.sh

# 3. Run batch docking (requires AutoDock Vina) & parse logs
bash scripts/run_batch_docking.sh
python3 scripts/parse_vina_results.py

# 4. Run Stage 6A statistical/scaffold analysis & Stage 6B interaction profiling
python3 scripts/analyze_stage6a.py
python3 scripts/profile_interactions.py
```

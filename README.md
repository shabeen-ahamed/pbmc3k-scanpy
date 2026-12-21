# Single-Cell RNA-Seq & Cell-Cell Communication Analysis of Human PBMCs (PBMC 3k)

An end-to-end single-cell transcriptomics pipeline built in **Linux (WSL)** using **Scanpy**, **LIANA+**, and **scikit-learn** analyzing **2,700 peripheral blood mononuclear cells (PBMCs)** from a healthy human donor (10x Genomics v1.1.0).

![PBMC 3k Annotated UMAP](results/figures/umap_cell_types_clean.png)

## Key Highlights & Results
* **Quality Control & Preprocessing:** Filtered 2,700 raw barcodes and 32,738 genes down to **2,638 high-quality cells** and **13,714 expressed genes** (`200-2,500` genes/cell, `<5%` mitochondrial RNA), followed by log-normalization, selection of **1,838 highly variable genes (HVGs)**, covariate regression (`total_counts`, `pct_counts_mt`), and 50-PC dimensionality reduction.
* **Unsupervised Clustering & Cell-Type Annotation:** Built a k-nearest neighbors graph (`n_neighbors=10`, 40 PCs), UMAP embedding, and Leiden clustering (`resolution=0.6`), resolving **7 immune populations** validated via Wilcoxon rank-sum differential expression and canonical markers:
  * **CD4 T cells** (`IL7R`, `CCR7`): 1,185 cells (44.92%)
  * **CD14 Monocytes** (`CD14`, `LYZ`): 487 cells (18.46%)
  * **CD8 T / NK cells** (`CD8A`, `CD8B`, `GNLY`, `NKG7`): 427 cells (16.19%)
  * **B cells** (`MS4A1`, `CD79A`): 341 cells (12.93%)
  * **FCGR3A Monocytes** (`FCGR3A`, `MS4A7`): 149 cells (5.65%)
  * **Dendritic cells** (`FCER1A`, `CST3`): 36 cells (1.36%)
  * **Megakaryocytes** (`PPBP`): 13 cells (0.49%)
* **Cell-Cell Communication (LIANA+):** Inferred **2,719 consensus ligand-receptor interactions** across immune subsets, identifying **CD14 Monocytes** as the primary signaling hub driven by `S100A8/S100A9-CD68/ITGB2` myeloid crosstalk alongside `HLA-B-CD3D` and `B2M-CD1C` antigen-presentation axes.
* **Supervised Cell-Type Classification (ML):** Trained multi-class **Logistic Regression (96.59% test accuracy, macro F1 = 0.97)** and **Random Forest (96.02% test accuracy)** models on the top 40 PCA embeddings.

## Visual Summary

| Top Communicating Cell Pairs (LIANA+) | ML Cell-Type Classifier Confusion Matrix |
| :---: | :---: |
| ![LIANA Top Pairs](results/figures/liana_top_pairs_bar.png) | ![ML Confusion Matrix](results/figures/ml_confusion_matrix.png) |

## Repository Structure
- `data/`: Dataset source & metadata notes (raw matrices gitignored)
- `notebooks/`: Reproducible Jupyter notebook (`01_pbmc3k_scanpy.ipynb`)
- `scripts/`: Linux setup script (`00_setup_environment.sh`) & exported Python script (`01_pbmc3k_scanpy.py`)
- `results/figures/`: QC plots, UMAPs, dot plots, LIANA+ charts, and ML confusion matrix
- `results/tables/`: Wilcoxon DE markers, cell counts, and LIANA+ interaction table
- `environment.yml` & `requirements.txt`: Exact Conda & pip environment dependencies

## Reproducibility (Linux / WSL)
1. `conda env create -f environment.yml`
2. `conda activate sc-pbmc3k`
3. `jupyter notebook notebooks/01_pbmc3k_scanpy.ipynb`

*Note: Secondary re-analysis of publicly available 10x Genomics PBMC 3k reference data.*

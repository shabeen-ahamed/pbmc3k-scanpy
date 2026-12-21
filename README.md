# Single-Cell RNA-Seq & Cell-Cell Communication Analysis of Human PBMCs (PBMC 3k)

An end-to-end single-cell transcriptomics pipeline built with **Scanpy**, **LIANA+** and **scikit-learn**, analysing **2,700 peripheral blood mononuclear cells (PBMCs)** from a healthy human donor (10x Genomics, Cell Ranger v1.1.0).

![PBMC 3k Annotated UMAP](results/figures/umap_cell_types_clean.png)

## Key Highlights & Results

* **Quality Control & Preprocessing:** Filtered 2,700 raw barcodes and 32,738 genes down to **2,638 high-quality cells** and **13,714 expressed genes** (at least 200 and fewer than 2,500 genes per cell, `<5%` mitochondrial RNA), followed by log-normalisation, selection of **1,838 highly variable genes (HVGs)**, regression of `total_counts` and `pct_counts_mt`, and PCA.
* **Unsupervised Clustering & Cell-Type Annotation:** Built a k-nearest neighbours graph (`n_neighbors=10`, 40 PCs), a UMAP embedding and Leiden clusters (`resolution=0.6`), resolving **7 immune populations** annotated with Wilcoxon rank-sum marker genes and canonical markers:
  * **CD4 T cells** (`IL7R`, `CCR7`): 1,189 cells (45.07%)
  * **CD14 Monocytes** (`CD14`, `LYZ`): 487 cells (18.46%)
  * **CD8 T / NK cells** (`CD8A`, `CD8B`, `GNLY`, `NKG7`): 423 cells (16.03%)
  * **B cells** (`MS4A1`, `CD79A`): 341 cells (12.93%)
  * **FCGR3A Monocytes** (`FCGR3A`, `MS4A7`): 149 cells (5.65%)
  * **Dendritic cells** (`FCER1A`, `CST3`): 36 cells (1.36%)
  * **Megakaryocytes** (`PPBP`): 13 cells (0.49%)
* **Cell-Cell Communication (LIANA+):** Inferred **2,737 consensus ligand-receptor interactions** between the immune populations. **CD14 Monocytes** contribute the most interactions among the top 100 (37 of 100), led by `S100A8`/`S100A9`-`CD68`/`ITGB2` pairs, alongside `HLA-B`-`CD3D` and `B2M`-`CD1C` pairs.
* **Supervised Cell-Type Classification (ML):** Trained multi-class **Logistic Regression (97.16% test accuracy, macro F1 = 0.97)** and **Random Forest (96.02% test accuracy)** models on the first 40 principal components.

## Visual Summary

| Top Communicating Cell Pairs (LIANA+) | ML Cell-Type Classifier Confusion Matrix |
| :---: | :---: |
| ![LIANA Top Pairs](results/figures/liana_top_pairs_bar.png) | ![ML Confusion Matrix](results/figures/ml_confusion_matrix.png) |

| Top 20 LIANA+ Ligand-Receptor Pairs by Source Cell Type |
| :---: |
| ![LIANA Top 20 Dot Plot](results/figures/liana_top20_dotplot.png) |

## Repository Structure

```text
.
├── data/
│   ├── pbmc3k_raw.h5ad        # Raw PBMC 3k count matrix (included)
│   └── README.md              # Dataset source and metadata
├── notebooks/
│   └── 01_pbmc3k_scanpy.ipynb # Annotated, fully executed notebook
├── scripts/
│   ├── 00_setup_environment.sh
│   └── 01_pbmc3k_scanpy.py    # Same analysis as a standalone script
├── results/
│   ├── 01_pbmc3k_scanpy.html  # HTML export of the executed notebook
│   ├── figures/               # QC plots, UMAPs, dot plots, LIANA+ plots, confusion matrix
│   └── tables/                # Cell-type counts, Wilcoxon markers, LIANA+ interactions
├── environment.yml            # Conda environment (installs requirements.txt via pip)
├── requirements.txt           # Pinned pip dependencies
├── LICENSE                    # MIT License
└── README.md
```

Intermediate `.h5ad` checkpoints are written to `write/`, which is gitignored.

## How to Run

```bash
git clone https://github.com/shabeen-ahamed/pbmc3k-scanpy.git
cd pbmc3k-scanpy

# Option A: conda
conda env create -f environment.yml
conda activate sc-pbmc3k

# Option B: pip (Python 3.12)
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Then either run the script from the repository root:

```bash
python scripts/01_pbmc3k_scanpy.py
```

or open the notebook and choose *Restart & Run All*:

```bash
jupyter notebook notebooks/01_pbmc3k_scanpy.ipynb
```

Both read the data from `data/pbmc3k_raw.h5ad` and write figures to `results/figures/` and tables to `results/tables/`. Random seeds are fixed, so repeated runs give identical outputs.

## Limitations & Notes

* **Classifier:** the cell-type labels were defined by clustering in the same PCA space that the classifiers use as features, so the high test accuracy shows that the annotated clusters are well separated. It is not an independent measure of performance on new data.
* **CD8 T and NK cells:** at Leiden resolution 0.6 these two populations are not separated and share one cluster, labelled "CD8 T / NK cells".
* **Small populations:** the test set contains only 7 dendritic cells and 3 megakaryocytes, so per-class scores for these types are based on very few cells.
* **LIANA+:** ligand-receptor results are computational predictions based on expression and curated interaction databases. They are hypotheses about possible communication, not experimentally confirmed signalling.
* **Doublets:** QC removes cells with 2,500 or more detected genes as high-gene-count outliers, which can include doublets. No dedicated doublet-detection tool such as Scrublet was run.
* **Software versions:** the committed results were produced with the pinned versions in `requirements.txt` (Scanpy 1.12.6, LIANA 2.1.2). Other versions can shift a few cells between clusters and change counts slightly.

## Data Source & References

* Data: 10x Genomics, *3k PBMCs from a Healthy Donor* (Cell Ranger v1.1.0), loaded with `scanpy.datasets.pbmc3k()`. Secondary re-analysis of publicly available data.
* Wolf FA, Angerer P, Theis FJ (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology* 19:15.
* Dimitrov D et al. (2024). LIANA+: an all-in-one cell-cell communication framework. *Nature Cell Biology* 26:1613-1622.

## License

This project is released under the [MIT License](LICENSE).

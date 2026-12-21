#!/usr/bin/env python
"""PBMC 3k single-cell RNA-seq pipeline: QC, clustering, annotation, LIANA+ and ML classifier.

Run from anywhere with:  python scripts/01_pbmc3k_scanpy.py
All paths are resolved relative to the repository root, so the script does not
depend on the folder it is started from. Intermediate .h5ad checkpoints are
written to write/ (gitignored).
"""

import math
import warnings
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless backend so the script runs without a display

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from matplotlib.lines import Line2D
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, classification_report, confusion_matrix, f1_score
from sklearn.model_selection import train_test_split

import liana as li

SEED = 0
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "pbmc3k_raw.h5ad"
FIGDIR = ROOT / "results" / "figures"
TABLEDIR = ROOT / "results" / "tables"
WRITEDIR = ROOT / "write"

warnings.filterwarnings("ignore")

np.random.seed(SEED)
sc.settings.verbosity = 1
sc.settings.autoshow = False
sc.set_figure_params(dpi=120, facecolor="white")
for d in (FIGDIR, TABLEDIR, WRITEDIR):
    d.mkdir(parents=True, exist_ok=True)


def save_fig(name):
    """Save the current matplotlib figure into results/figures and close it."""
    plt.savefig(FIGDIR / name, dpi=150, bbox_inches="tight")
    plt.close("all")


WRAP = {
    "CD14 Monocytes": "CD14\nMonocytes",
    "FCGR3A Monocytes": "FCGR3A\nMonocytes",
    "CD4 T cells": "CD4 T\ncells",
    "CD8 T / NK cells": "CD8 T /\nNK cells",
    "Dendritic cells": "Dendritic\ncells",
    "B cells": "B cells",
    "Megakaryocytes": "Megakaryocytes",
}


def liana_dotplot(liana_res, out, top_n=20):
    """Dot plot of the top ligand-receptor pairs, one panel per source cell type.

    The top `top_n` pairs are chosen by their best (lowest) consensus magnitude
    rank across all source-target combinations, matching LIANA's own top_n rule.
    Dot colour is -log10(magnitude_rank) and dot size is -log10(specificity_rank),
    so larger and brighter dots mean stronger / more specific interactions.
    Source labels are wrapped onto two lines so they never overlap.
    """
    res = liana_res.copy()
    res["interaction"] = res["ligand_complex"].astype(str) + " -> " + res["receptor_complex"].astype(str)
    best = res.groupby("interaction")["magnitude_rank"].min().sort_values()
    top = best.head(top_n).index.tolist()
    res = res[res["interaction"].isin(top)].copy()
    eps = np.finfo(float).eps
    res["mag"] = -np.log10(res["magnitude_rank"] + eps)
    res["spec"] = -np.log10(res["specificity_rank"] + eps)
    inter_order = top[::-1]  # strongest pair at the top
    sources = sorted(liana_res["source"].astype(str).unique())
    targets = sorted(liana_res["target"].astype(str).unique())

    fig, axes = plt.subplots(
        1, len(sources), figsize=(2.0 * len(sources) + 3.4, 0.40 * len(inter_order) + 3.0), sharey=True
    )
    axes = np.atleast_1d(axes)
    cmap = plt.get_cmap("viridis")
    norm = plt.Normalize(res["mag"].min(), res["mag"].max())
    smin, smax = res["spec"].min(), res["spec"].max()

    def dot_size(v):
        return 20 + 160 * (v - smin) / (smax - smin) if smax > smin else 100

    for ax, src in zip(axes, sources):
        sub = res[res["source"].astype(str) == src]
        ax.scatter(
            [targets.index(t) for t in sub["target"].astype(str)],
            [inter_order.index(i) for i in sub["interaction"]],
            c=sub["mag"], cmap=cmap, norm=norm,
            s=[dot_size(v) for v in sub["spec"]], edgecolors="none",
        )
        ax.set_xticks(range(len(targets)))
        ax.set_xticklabels(targets, rotation=90, fontsize=8.5)
        ax.set_xlim(-0.6, len(targets) - 0.4)
        ax.set_ylim(-0.6, len(inter_order) - 0.4)
        ax.set_yticks(range(len(inter_order)))
        ax.set_yticklabels(inter_order, fontsize=9)
        ax.set_title(WRAP.get(src, src), fontsize=9.5, pad=6)
        ax.grid(True, color="#e6e6e6", linewidth=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(length=0)
    axes[0].set_ylabel("Interactions (Ligand -> Receptor)", fontsize=11)
    fig.suptitle(f"Top {top_n} LIANA+ consensus ligand-receptor pairs by source cell type", fontsize=13)
    fig.supxlabel("Target cell type", fontsize=11)
    fig.tight_layout(rect=(0, 0.0, 0.88, 1.0))

    cax = fig.add_axes([0.905, 0.62, 0.011, 0.24])
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=norm), cax=cax)
    cb.set_label("Magnitude\n(-log10 rank)", fontsize=9)
    cb.ax.tick_params(labelsize=8)
    ticks = np.linspace(smin, smax, 3)
    handles = [
        Line2D([], [], marker="o", linestyle="", color="#555555",
               markersize=math.sqrt(dot_size(v)), label=f"{v:.1f}")
        for v in ticks
    ]
    fig.legend(handles=handles, title="Specificity\n(-log10 rank)", loc="center left",
               bbox_to_anchor=(0.895, 0.40), frameon=False, fontsize=8,
               title_fontsize=9, labelspacing=1.2)
    fig.savefig(out, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 1. Load data and quality control
# ---------------------------------------------------------------------------
adata = sc.read_h5ad(DATA)
print("scanpy", version("scanpy"))
print(adata)

adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
print(adata.var["mt"].sum(), "mitochondrial genes")
print(adata.obs[["n_genes_by_counts", "total_counts", "pct_counts_mt"]].median())

sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
             jitter=0.4, multi_panel=True, show=False)
save_fig("violin_qc_before.png")
sc.pl.scatter(adata, x="total_counts", y="pct_counts_mt", show=False)
save_fig("scatter_counts_vs_mt.png")

n0, g0 = adata.n_obs, adata.n_vars
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
adata = adata[adata.obs["n_genes_by_counts"] < 2500, :].copy()
adata = adata[adata.obs["pct_counts_mt"] < 5, :].copy()
print("before:", n0, "cells,", g0, "genes")
print("after:", adata.n_obs, "cells,", adata.n_vars, "genes")

sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
             jitter=0.4, multi_panel=True, show=False)
save_fig("violin_qc_after.png")
adata.write(WRITEDIR / "pbmc3k_qc.h5ad", compression="gzip")

# ---------------------------------------------------------------------------
# 2. Normalisation, highly variable genes, PCA, neighbours, UMAP, Leiden
# ---------------------------------------------------------------------------
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata.copy()  # keep log-normalised expression for DE and LIANA+

sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
print("highly variable genes:", int(adata.var["highly_variable"].sum()))
sc.pl.highly_variable_genes(adata, show=False)
save_fig("filter_genes_dispersion_hvg.png")

adata = adata[:, adata.var["highly_variable"]].copy()
sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, svd_solver="arpack", random_state=SEED)
sc.pl.pca_variance_ratio(adata, log=True, n_pcs=50, show=False)
save_fig("pca_variance_ratio_pca_variance.png")
adata.write(WRITEDIR / "pbmc3k_pca.h5ad", compression="gzip")

sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40, random_state=SEED)
sc.tl.umap(adata, random_state=SEED)
sc.tl.leiden(adata, resolution=0.6, flavor="igraph", n_iterations=2, directed=False,
             random_state=SEED, key_added="leiden_06")
print(adata.obs["leiden_06"].value_counts())
sc.pl.umap(adata, color=["leiden_06", "CST3", "NKG7", "CD79A"], use_raw=True, show=False)
save_fig("umap_leiden_markers.png")

# ---------------------------------------------------------------------------
# 3. Marker genes and cell-type annotation
# ---------------------------------------------------------------------------
sc.tl.rank_genes_groups(adata, groupby="leiden_06", method="wilcoxon", use_raw=True)
sc.tl.dendrogram(adata, groupby="leiden_06")
sc.pl.rank_genes_groups_dotplot(adata, n_genes=4, groupby="leiden_06", show=False)
save_fig("dotplot__top_markers.png")
markers_df = sc.get.rank_genes_groups_df(adata, group=None)
markers_df.to_csv(TABLEDIR / "leiden_06_wilcoxon_markers.csv", index=False)
print("Saved markers table:", markers_df.shape)

canonical_markers = {
    "CD4 T": ["IL7R", "CCR7"],
    "CD14 Monocytes": ["CD14", "LYZ"],
    "B cells": ["MS4A1", "CD79A"],
    "CD8 T": ["CD8A", "CD8B"],
    "NK": ["GNLY", "NKG7"],
    "FCGR3A Monocytes": ["FCGR3A", "MS4A7"],
    "Dendritic": ["FCER1A", "CST3"],
    "Megakaryocytes": ["PPBP"],
}
dp = sc.pl.dotplot(adata, canonical_markers, groupby="leiden_06", use_raw=True,
                   show=False, return_fig=True)
dp.savefig(FIGDIR / "dotplot__canonical_leiden.png", dpi=150, bbox_inches="tight")
plt.close("all")

genes_to_check = ["IL7R", "CCR7", "CD14", "LYZ", "MS4A1", "CD79A", "CD8A", "CD8B",
                  "GNLY", "NKG7", "FCGR3A", "MS4A7", "FCER1A", "CST3", "PPBP"]
expr_df = pd.DataFrame(
    adata.raw[:, genes_to_check].X.toarray(),
    columns=genes_to_check,
    index=adata.obs["leiden_06"],
).groupby(level=0, observed=False).mean().round(2)
print(expr_df)

cluster_to_celltype = {
    "0": "CD4 T cells",
    "1": "B cells",
    "2": "CD14 Monocytes",
    "3": "CD8 T / NK cells",
    "4": "FCGR3A Monocytes",
    "5": "Dendritic cells",
    "6": "Megakaryocytes",
}
adata.obs["cell_type"] = adata.obs["leiden_06"].map(cluster_to_celltype).astype("category")

sc.pl.umap(adata, color="cell_type", legend_loc="right margin",
           title="PBMC 3k Annotated Cell Types", show=False)
save_fig("umap_cell_types.png")
dp = sc.pl.dotplot(adata, canonical_markers, groupby="cell_type", use_raw=True,
                   show=False, return_fig=True)
dp.savefig(FIGDIR / "dotplot__canonical_annotated.png", dpi=150, bbox_inches="tight")
plt.close("all")
sc.pl.umap(adata, color="cell_type", legend_loc="right margin",
           title="PBMC 3k Annotated Immune Cell Types", show=False)
save_fig("umap_cell_types_clean.png")

counts_df = adata.obs["cell_type"].value_counts().rename_axis("cell_type").reset_index(name="cell_count")
counts_df["percentage"] = (counts_df["cell_count"] / len(adata) * 100).round(2)
counts_df.to_csv(TABLEDIR / "cell_type_counts.csv", index=False)
print(counts_df)
adata.write(WRITEDIR / "pbmc3k_annotated.h5ad", compression="gzip")

# ---------------------------------------------------------------------------
# 4. Cell-cell communication with LIANA+
# ---------------------------------------------------------------------------
li.mt.rank_aggregate(adata, groupby="cell_type", resource_name="consensus",
                     expr_prop=0.1, use_raw=True, seed=1337, verbose=False)
liana_res = adata.uns["liana_res"].sort_values("magnitude_rank")
liana_res.to_csv(TABLEDIR / "liana_pbmc3k_interactions.csv", index=False)
print("Total ligand-receptor interactions found:", len(liana_res))
print(liana_res[["source", "target", "ligand_complex", "receptor_complex",
                 "magnitude_rank", "specificity_rank"]].head(12))

liana_dotplot(liana_res, FIGDIR / "liana_top20_dotplot.png", top_n=20)

top_pairs = liana_res.head(100)
pair_counts = (top_pairs["source"].astype(str) + " -> " + top_pairs["target"].astype(str)).value_counts().head(12)
plt.figure(figsize=(9, 5))
pair_counts.sort_values().plot(kind="barh", color="#1B6B88")
plt.xlabel("Count among Top 100 Consensus Interactions")
plt.title("Top Communicating Immune Cell Pairs (LIANA+)")
plt.tight_layout()
save_fig("liana_top_pairs_bar.png")
adata.write(WRITEDIR / "pbmc3k_liana.h5ad", compression="gzip")

# ---------------------------------------------------------------------------
# 5. Supervised cell-type classifier (scikit-learn)
# ---------------------------------------------------------------------------
X = adata.obsm["X_pca"][:, :40]
y = adata.obs["cell_type"].astype(str)
X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42, stratify=y)

lr = LogisticRegression(max_iter=1000, random_state=42).fit(X_train, y_train)
rf = RandomForestClassifier(n_estimators=200, random_state=42).fit(X_train, y_train)
y_pred_lr = lr.predict(X_test)
y_pred_rf = rf.predict(X_test)

print(f"Logistic Regression Test Accuracy: {accuracy_score(y_test, y_pred_lr):.4f}")
print(f"Logistic Regression Macro F1:      {f1_score(y_test, y_pred_lr, average='macro'):.4f}")
print(f"Random Forest Test Accuracy:       {accuracy_score(y_test, y_pred_rf):.4f}\n")
print("Classification Report (Logistic Regression):")
print(classification_report(y_test, y_pred_lr, zero_division=0))

labels = sorted(y.unique())
cm = confusion_matrix(y_test, y_pred_lr, labels=labels)
plt.figure(figsize=(8, 6))
sns.heatmap(cm, annot=True, fmt="d", cmap="Blues", xticklabels=labels, yticklabels=labels)
plt.xlabel("Predicted Cell Type")
plt.ylabel("True Cell Type")
plt.title(f"PBMC 3k Cell-Type Classifier Confusion Matrix (Acc = {accuracy_score(y_test, y_pred_lr):.2%})")
plt.xticks(rotation=35, ha="right")
plt.tight_layout()
save_fig("ml_confusion_matrix.png")

print("Pipeline finished. Figures ->", FIGDIR.relative_to(ROOT), "| tables ->", TABLEDIR.relative_to(ROOT))

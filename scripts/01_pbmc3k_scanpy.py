#!/usr/bin/env python
# coding: utf-8

# In[1]:


get_ipython().run_line_magic('cd', '~/projects/pbmc3k-scanpy')
import scanpy as sc
from importlib.metadata import version
from pathlib import Path

sc.settings.verbosity = 3
sc.set_figure_params(dpi=120, facecolor='white')
sc.settings.figdir = 'results/figures/'

Path('results/figures').mkdir(parents=True, exist_ok=True)
Path('results/tables').mkdir(parents=True, exist_ok=True)
Path('write').mkdir(exist_ok=True)

adata = sc.read_h5ad('write/pbmc3k_raw.h5ad')
print('scanpy', version('scanpy'))
print(adata)


# In[2]:


adata.var['mt'] = adata.var_names.str.startswith('MT-')
sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)

print(adata.var['mt'].sum(), 'mitochondrial genes')
print(adata.obs[['n_genes_by_counts', 'total_counts', 'pct_counts_mt']].median())

sc.pl.violin(adata, ['n_genes_by_counts', 'total_counts', 'pct_counts_mt'],
             jitter=0.4, multi_panel=True, show=False, save='_qc_before.png')
sc.pl.scatter(adata, x='total_counts', y='pct_counts_mt', show=False, save='_counts_vs_mt.png')


# In[3]:


n0, g0 = adata.n_obs, adata.n_vars
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
adata = adata[adata.obs['n_genes_by_counts'] < 2500, :].copy()
adata = adata[adata.obs['pct_counts_mt'] < 5, :].copy()

print('before:', n0, 'cells,', g0, 'genes')
print('after:', adata.n_obs, 'cells,', adata.n_vars, 'genes')

sc.pl.violin(adata, ['n_genes_by_counts', 'total_counts', 'pct_counts_mt'],
             jitter=0.4, multi_panel=True, show=False, save='_qc_after.png')

adata.write('write/pbmc3k_qc.h5ad', compression='gzip')


# In[4]:


sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# Freeze log-normalised expression for downstream marker scoring, DE, and LIANA+
adata.raw = adata.copy()

sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
print('highly variable genes:', adata.var['highly_variable'].sum())

sc.pl.highly_variable_genes(adata, show=False, save='_hvg.png')


# In[5]:


adata = adata[:, adata.var['highly_variable']].copy()
sc.pp.regress_out(adata, ['total_counts', 'pct_counts_mt'])
sc.pp.scale(adata, max_value=10)

sc.tl.pca(adata, svd_solver='arpack')
sc.pl.pca_variance_ratio(adata, log=True, n_pcs=50, show=False, save='_pca_variance.png')

adata.write('write/pbmc3k_pca.h5ad', compression='gzip')
print('PCA complete and saved to write/pbmc3k_pca.h5ad!')


# In[6]:


sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.6, flavor='igraph', n_iterations=2, directed=False, key_added='leiden_06')

print(adata.obs['leiden_06'].value_counts())
sc.pl.umap(adata, color=['leiden_06', 'CST3', 'NKG7', 'CD79A'], use_raw=True, show=False, save='_leiden_markers.png')


# In[8]:


import pandas as pd

sc.tl.rank_genes_groups(adata, groupby='leiden_06', method='wilcoxon', use_raw=True)
sc.pl.rank_genes_groups_dotplot(adata, n_genes=4, groupby='leiden_06', show=False, save='_top_markers.png')

markers_df = sc.get.rank_genes_groups_df(adata, group=None)
markers_df.to_csv('results/tables/leiden_06_wilcoxon_markers.csv', index=False)
print('Saved markers table:', markers_df.shape)


# In[9]:


canonical_markers = {
    'CD4 T': ['IL7R', 'CCR7'],
    'CD14 Monocytes': ['CD14', 'LYZ'],
    'B cells': ['MS4A1', 'CD79A'],
    'CD8 T': ['CD8A', 'CD8B'],
    'NK': ['GNLY', 'NKG7'],
    'FCGR3A Monocytes': ['FCGR3A', 'MS4A7'],
    'Dendritic': ['FCER1A', 'CST3'],
    'Megakaryocytes': ['PPBP']
}

sc.pl.dotplot(adata, canonical_markers, groupby='leiden_06', use_raw=True, show=False, save='_canonical_leiden.png')


# In[10]:


import pandas as pd

genes_to_check = ['IL7R', 'CCR7', 'CD14', 'LYZ', 'MS4A1', 'CD79A', 'CD8A', 'CD8B', 'GNLY', 'NKG7', 'FCGR3A', 'MS4A7', 'FCER1A', 'CST3', 'PPBP']
expr_df = pd.DataFrame(
    adata.raw[:, genes_to_check].X.toarray(),
    columns=genes_to_check,
    index=adata.obs['leiden_06']
).groupby(level=0, observed=False).mean().round(2)

print(expr_df)
sc.pl.dotplot(adata, canonical_markers, groupby='leiden_06', use_raw=True, show=True)


# In[11]:


cluster_to_celltype = {
    '0': 'CD4 T cells',
    '1': 'B cells',
    '2': 'CD14 Monocytes',
    '3': 'CD8 T / NK cells',
    '4': 'FCGR3A Monocytes',
    '5': 'Dendritic cells',
    '6': 'Megakaryocytes'
}

adata.obs['cell_type'] = adata.obs['leiden_06'].map(cluster_to_celltype)

# Save annotated UMAP & canonical dot plot by cell type
sc.pl.umap(adata, color='cell_type', legend_loc='on data', title='PBMC 3k Annotated Cell Types',
           show=True, save='_cell_types.png')
sc.pl.dotplot(adata, canonical_markers, groupby='cell_type', use_raw=True,
              show=False, save='_canonical_annotated.png')

# Export cell type counts and percentages table
counts_df = adata.obs['cell_type'].value_counts().rename_axis('cell_type').reset_index(name='cell_count')
counts_df['percentage'] = (counts_df['cell_count'] / len(adata) * 100).round(2)
counts_df.to_csv('results/tables/cell_type_counts.csv', index=False)
print(counts_df)

# Save Week 2 checkpoint
adata.write('write/pbmc3k_annotated.h5ad', compression='gzip')
print('Week 2 complete! Saved write/pbmc3k_annotated.h5ad')


# In[12]:


import liana as li

# Ensure cell_type is categorical for LIANA+
adata.obs['cell_type'] = adata.obs['cell_type'].astype('category')

# Run LIANA+ consensus ligand-receptor inference
li.mt.rank_aggregate(
    adata,
    groupby='cell_type',
    resource_name='consensus',
    expr_prop=0.1,
    use_raw=True,
    verbose=True
)

# Extract and sort top consensus interactions
liana_res = adata.uns['liana_res'].sort_values('magnitude_rank')
liana_res.to_csv('results/tables/liana_pbmc3k_interactions.csv', index=False)

print('Total ligand-receptor interactions found:', len(liana_res))
print(liana_res[['source', 'target', 'ligand_complex', 'receptor_complex', 'magnitude_rank', 'specificity_rank']].head(12))


# In[13]:


import matplotlib.pyplot as plt

# 1. LIANA+ dot plot of top 20 ligand-receptor pairs
p = li.pl.dotplot(
    adata=adata,
    colour='magnitude_rank',
    size='specificity_rank',
    inverse_colour=True,
    inverse_size=True,
    top_n=20,
    orderby='magnitude_rank',
    orderby_ascending=True,
    figure_size=(11, 7)
)
p.save('results/figures/liana_top20_dotplot.png', dpi=150)

# 2. Bar chart of total high-confidence interactions per sender -> receiver pair
top_pairs = liana_res.head(100)
pair_counts = (top_pairs['source'].astype(str) + ' -> ' + top_pairs['target'].astype(str)).value_counts().head(12)

plt.figure(figsize=(9, 5))
pair_counts.sort_values().plot(kind='barh', color='#1B6B88')
plt.xlabel('Count among Top 100 Consensus Interactions')
plt.title('Top Communicating Immune Cell Pairs (LIANA+)')
plt.tight_layout()
plt.savefig('results/figures/liana_top_pairs_bar.png', dpi=150)
plt.show()

# Save Week 3 checkpoint
adata.write('write/pbmc3k_liana.h5ad', compression='gzip')
print('Week 3 complete! Saved write/pbmc3k_liana.h5ad')


# In[14]:


import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.model_selection import train_test_split
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, classification_report, confusion_matrix

# 1. Features = top 40 Principal Components; Target = annotated cell_type
X = adata.obsm['X_pca'][:, :40]
y = adata.obs['cell_type'].astype(str)

X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.2, random_state=42, stratify=y
)

# 2. Train Logistic Regression & Random Forest
lr = LogisticRegression(max_iter=1000, random_state=42).fit(X_train, y_train)
rf = RandomForestClassifier(n_estimators=200, random_state=42).fit(X_train, y_train)

y_pred_lr = lr.predict(X_test)
y_pred_rf = rf.predict(X_test)

print(f"Logistic Regression Test Accuracy: {accuracy_score(y_test, y_pred_lr):.4f}")
print(f"Random Forest Test Accuracy:       {accuracy_score(y_test, y_pred_rf):.4f}\n")
print("Classification Report (Logistic Regression):")
print(classification_report(y_test, y_pred_lr, zero_division=0))

# 3. Plot & save Confusion Matrix
labels = sorted(y.unique())
cm = confusion_matrix(y_test, y_pred_lr, labels=labels)

plt.figure(figsize=(8, 6))
sns.heatmap(cm, annot=True, fmt='d', cmap='Blues', xticklabels=labels, yticklabels=labels)
plt.xlabel('Predicted Cell Type')
plt.ylabel('True Cell Type')
plt.title(f'PBMC 3k Cell-Type Classifier Confusion Matrix (Acc = {accuracy_score(y_test, y_pred_lr):.2%})')
plt.xticks(rotation=35, ha='right')
plt.tight_layout()
plt.savefig('results/figures/ml_confusion_matrix.png', dpi=150)
plt.show()

# 4. Save a crisp, non-overlapping UMAP legend for your GitHub README
sc.pl.umap(adata, color='cell_type', legend_loc='right margin',
           title='PBMC 3k Annotated Immune Cell Types', show=True, save='_cell_types_clean.png')


# In[ ]:





# Data

- **Dataset:** 3k PBMCs from a Healthy Donor (10x Genomics, Cell Ranger v1.1.0, hg19)
- **Source:** 10x Genomics public dataset "3k PBMCs from a Healthy Donor" ([filtered matrix download](https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz)), retrieved with `scanpy.datasets.pbmc3k()` on 2026-12-21
- **File:** `pbmc3k_raw.h5ad` (included in this repository)
- **Shape:** 2,700 barcodes (cells) x 32,738 genes, raw counts

The notebook and script read this file from `data/pbmc3k_raw.h5ad`.

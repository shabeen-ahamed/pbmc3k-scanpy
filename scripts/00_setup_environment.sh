#!/usr/bin/env bash
# Reproducible Linux / WSL environment setup for PBMC 3k single-cell analysis

mkdir -p ~/projects/pbmc3k-scanpy/{data,notebooks,scripts,results/figures,results/tables,write}
cd ~/projects/pbmc3k-scanpy

conda create -n sc-pbmc3k -c conda-forge python=3.12 scanpy python-igraph leidenalg matplotlib pandas jupyter seaborn scikit-learn -y
conda activate sc-pbmc3k
pip install liana

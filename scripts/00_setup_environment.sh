#!/usr/bin/env bash
# Create the conda environment for the PBMC 3k single-cell analysis.
# Run from the repository root:  bash scripts/00_setup_environment.sh
set -euo pipefail

cd "$(dirname "$0")/.."
conda env create -f environment.yml

echo
echo "Environment created. Activate it with:  conda activate sc-pbmc3k"
echo "Then run:  python scripts/01_pbmc3k_scanpy.py"
echo "      or:  jupyter notebook notebooks/01_pbmc3k_scanpy.ipynb"

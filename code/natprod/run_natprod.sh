#!/bin/sh
# Natural products, PubChem and random molecules: Figures 4 and S4.
# Run from the project root, with the data of Rutter et al. (2026) in data/rutter2026/Data.
set -e
python3 -I code/natprod/00_pubchem_table.py
until python3 -I code/natprod/00b_pubchem_smiles_sample.py 600 | grep -q '^done'; do :; done
python3 -I code/natprod/00c_pubchem_sample_join.py
gzip -kf output/natprod/pubchem_sample.tsv
python3 -I code/natprod/00d_coconut_table.py
python3 -I code/natprod/01_features.py output/natprod/coconut60.parquet output/natprod/coconut_features.parquet
python3 -I code/natprod/02_features_extra.py output/natprod/coconut_features.parquet
python3 -I code/natprod/03_summaries.py
python3 -I code/natprod/05_vocab_features.py output/natprod/coconut60.parquet output/natprod/coconut_vocab.parquet
python3 -I code/natprod/05_vocab_features.py output/natprod/pubchem_sample.tsv.gz output/natprod/pubchem_vocab.parquet
python3 -I code/natprod/06_matching.py
Rscript code/natprod/04_fig_natprod.R
python3 -I code/natprod/07_generative.py 250
python3 -I code/natprod/08_generative_summary.py
python3 -I code/natprod/10_ma_check.py
python3 -I code/natprod/11_large_molecules.py
Rscript code/natprod/09_fig_generative.R

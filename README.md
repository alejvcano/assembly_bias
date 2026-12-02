# Arrival bias masquerades as selection in assembly theory

Code and data for the paper by Alejandro V. Cano.

## Contents

| Folder | Contents |
|---|---|
| `code/` | Polymer model (`00`–`09`, `run_all.R`), peptide model (`peptides/`) and analysis of molecules (`natprod/`) |
| `data/jirasek2026/` | Assembly pathways and exploration ratios of Jirasek et al. (2026) |
| `data/rutter2026/` | Where to put the data of Rutter et al. (2026), see the README there |
| `output/` | Simulation results and summary tables |
| `figures/` | Figures of the paper |

## Running

Run everything from this folder. Simulation results are cached in `output/`, so each script redraws the figures from them unless the cached files are deleted.

```bash
Rscript code/run_all.R                        # polymer model, Figures 1, 2 and S1
Rscript code/peptides/run_peptides.R          # peptide model, Figures 3, S2 and S3
Rscript code/peptides/07_score_robustness.R   # random bond scores (SI)
sh code/natprod/run_natprod.sh                # molecules, Figures 4 and S4 (needs the data of Rutter et al.)
Rscript code/09_paper_numbers.R               # numbers.tex, every number quoted in the paper
```

Without the data of Rutter et al., Figures 4 and S4 can be redrawn from the tables in `output/natprod/` with `Rscript code/natprod/09_fig_generative.R` and `Rscript code/natprod/04_fig_natprod.R`.

The data of Rutter et al. are Python pickles. They are never unpickled with arbitrary classes. The COCONUT table is loaded with a loader that only accepts pandas and numpy classes (`code/natprod/safeload.py`), and the numeric columns of the 23 GB PubChem table are read by memory mapping. Its SMILES are sampled by reading the pickle opcodes directly (`00b_pubchem_smiles_sample.py`). That script can be resumed; to restart it, delete `output/natprod/pubchem_sample_state.json` and `output/natprod/pubchem_smiles_sample.tsv`.

## Requirements

- R 4.3 with data.table, ggplot2 and patchwork
- Python 3 with numpy, pandas, pyarrow, scipy, statsmodels, rdkit (2026.9.2) and assembly-theory (0.7.0)

## Data sources

- Jirasek et al. (2026), ACS Central Science, doi:10.1021/acscentsci.6c00618; code and data at github.com/croningp/peptide_selection (MIT licence).
- Rutter et al. (2026), PNAS 123(33):e2619198123, doi:10.1073/pnas.2619198123; data at doi:10.5281/zenodo.20586263 (CC BY 4.0).

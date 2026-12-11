# Revision analyses (December 2026)

This folder holds the analyses behind the revised manuscript *External validation failure and cohort-pooling bias in NMF-derived malignant cell state signatures for melanoma immune checkpoint blockade*.

The six CIRCUIT states, the seven benchmark signatures and the scoring code were frozen at commit [`d59b20d`](https://github.com/Nigmat-future/20260426-circuit-icb-pan-cancer-immune-checkpoint-blockade-resistance-cell-state-atlas/tree/d59b20d2312e3c39b39104c191257469fd127117) before any external cohort was scored. Nothing in this folder changes them. The analysis plan for the external test, written before the external scores were inspected, is [`external_validation/analysis_plan_2026-12-03_zh.md`](external_validation/analysis_plan_2026-12-03_zh.md) (in Chinese).

## Run order

Run the three stages in order. Each stage writes to its own `results/` folder, and later stages read earlier results by relative path, so keep the folder names as they are.

| Stage | Scripts | What it does |
|---|---|---|
| `external_validation/` | `00_fetch_repo_inputs.py`, then `01` to `05` | Scores Liu 2019 and Gide 2019 with the frozen signatures; primary hypothesis tests (stratified AUROC, within-stratum permutation, Holm); all 13 signatures per stratum with DeLong CIs and BH q; random-effects meta-analysis; leave-one-stratum-out models; structure-matched random-signature null; exploratory discovery-stage diagnostics |
| `pooling_diagnostics/` | `01`, `02`, `04`, `05`, `06` (`common.py` is a shared module) | Null simulations of pooled vs stratified tests; random-signature false-positive rates on real expression; cohort-label baselines; matched within-cohort permutation null for the six-state cross-validation |
| `revision/` | `01`, `02`, `05_*`, `06_*` | GEO download and score reproduction check; matched nulls in original and external cohorts; within/between-cohort decomposition of pooled AUROC; leave-one-study-out; Figures 1 to 6 (`06_draw_nature_style.py`, add `--tiff` for submission TIFFs; `04_audit_figures.py` checks them); S1 to S4 Tables (`06_build_supporting_tables.py`) |

Python 3.11 with numpy, pandas, scipy, scikit-learn, statsmodels, joblib, matplotlib, pyyaml, openpyxl, requests, Pillow and pypdf.

## Input data

Data files are not tracked. Place them as follows before running.

`external_validation/data_raw/`

- `repo/`: frozen signatures, scoring code and original-cohort scores from commit `d59b20d`. `00_fetch_repo_inputs.py` downloads them.
- `liu2019/RNA_TPM_matrix.txt`: Liu et al. 2019, *Nature Medicine*, Supplementary Data 2 (TPM).
- `liu2019/Supplemental_Table_1_wAge.tsv`: Liu et al. 2019 clinical table, from the `vanallenlab/schadendorf-pd1` GitHub repository.
- `gide2019/PD1-IPIPD1_counts.txt`: Gide et al. 2019 RNA-seq counts, from the `miabioinformatics` GitHub repository.
- `gide2019/mmc2.xlsx`, `gide2019/mmc3.xlsx`: Gide et al. 2019, *Cancer Cell*, supplementary tables with response annotations.
- `gide2019/ensembl_gene_lengths.tsv`: Ensembl BioMart export with columns Gene stable ID, Gene name, Transcript length (including UTRs and CDS), Ensembl Canonical. Used to convert Gide counts to TPM.

`revision/data_raw/`: `revision/scripts/01_download_and_verify_geo.py` downloads GSE78220 and GSE91061 from GEO, NCBI `Homo_sapiens.gene_info.gz`, and the discovery tables from commit `d59b20d`.

The discovery scRNA-seq pseudobulk profiles come from the public Zenodo compilation [10.5281/zenodo.14511579](https://doi.org/10.5281/zenodo.14511579), processed by the original pipeline in this repository.

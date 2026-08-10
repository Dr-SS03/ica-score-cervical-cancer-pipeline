# ICA Score: Cervical Cancer Multi-Omics Pipeline

Analysis code for computing and validating an **Immunogenicity Control Axis (ICA) Score** in TCGA-CESC (cervical cancer) using RNA-seq, DNA methylation, somatic mutation, and clinical data.

This repository contains **analysis code only** — no data, figures, or manuscript files are included.

## What the ICA Score is

The ICA Score is a quantitative operationalization of the broader Immunogenicity Control Axis framework and combines three standardized biological dimensions into a single composite score per tumor sample:

- **Epigenetic Axis** — HDAC/DNMT activity and MHC-I antigen-presentation silencing via DNA methylation
- **DDR Pathway Axis** — homologous recombination (HR) vs. NHEJ vs. alt-EJ repair pathway bias, plus COSMIC mutational signatures
- **Immune Axis** — CD8+ T cell, NK cell, and Treg infiltration, cytolytic activity, and IFN-γ response signatures

Two Two prespecified ICA hypotheses are evaluated computationally:

- **H2** — DDR pathway configuration is associated with mutational and neoantigen-related genomic features that may influence tumor immunogenicity
- **H5** — the composite ICA Score provides incremental prognostic information beyond tumor mutational burden (TMB), PD-L1 expression, and individual ICA axes in TCGA-CESC. Prediction of immunotherapy response requires validation in an independently treatment-annotated cohort

## Data source

All scripts pull from **TCGA-CESC** via the GDC Data Portal (using `TCGAbiolinks` in R), with optional validation on supplementary GEO cohorts (`GSE44001`, `GSE52903`). No data is bundled in this repo — running the scripts downloads data fresh from GDC/GEO into a local `data/` folder.

## Pipeline

Scripts are numbered and intended to run in order; each one reads the previous step's saved output from `data/TCGA_CESC/...` and writes its own results to a dedicated subfolder.

| Step | Script | Purpose |
|---|---|---|
| 1 | `01_TCGA_CESC_DataDownload.R` | Download RNA-seq (counts/FPKM), DNA methylation 450K, somatic MAF, and clinical data from GDC |
| 2 | `02_EpigeneticScoring.R` | ssGSEA/GSVA scoring of HDAC/DNMT activity + MHC-I methylation silencing |
| 3 | `03_DDRScoring.R` | GSVA scoring of HR/NHEJ/alt-EJ pathway bias + COSMIC signature extraction (maftools) |
| 4 | `04_ImmuneScoring.R` | Immune cell deconvolution (xCell/EPIC), cytolytic activity, IFN-γ signature scoring |
| 5 | `05_ICAScore_Clustering.R` | Composite ICA Score computation + NMF/ConsensusClusterPlus tumor clustering |
| 6 | `06_SurvivalAnalysis.R` | Kaplan-Meier curves, Cox regression, C-index comparison (ICA vs. TMB vs. PD-L1) — validates H5 |
| 7 | `07_MutSig_Neoantigen.py` | SigProfilerExtractor mutational signatures + neoantigen burden correlation — validates H2 |
| 8 | `08_CMap_Query.R` | CMap/LINCS query for natural compounds that modulate the ICA gene signature |
| 9 | `09_PPI_Network.py` | STRING DB protein-protein interaction network + hub gene / compound-target overlay |
| 10 | `10_ML_Classifier.py` | XGBoost / elastic net classifier predicting immunotherapy response from ICA components — validates H5 |

Supporting scripts:

- `download_methylation_local.sh` — local helper for bulk-downloading the 450K methylation array via `gdc-client` (run on a machine with sufficient disk space)
- `process_methylation.py` — builds the promoter-region methylation beta matrix and MHC Silencing Index from the raw files fetched above

## Requirements

**R ≥ 4.3** with Bioconductor packages: `TCGAbiolinks`, `GSVA`, `GSEABase`, `limma`, `minfi`, `maftools`, `ConsensusClusterPlus`, `NMF`, `ComplexHeatmap`, `survival`, `survminer`; CRAN packages: `tidyverse`, `data.table`, `glmnet`.

**Python ≥ 3.9** with: `pandas`, `numpy`, `scikit-learn`, `xgboost`, `networkx`, `matplotlib`, `seaborn`, `SigProfilerExtractor`, `SigProfilerMatrixGenerator`, `shap`, `lifelines`.

Each script lists its exact package requirements in a header comment and installs missing Bioconductor/CRAN packages automatically on first run.

## Notes

- Methylation 450K processing requires ~8–32 GB RAM; a Google Colab high-RAM runtime is recommended for steps 1–2 if running locally is not feasible.
- CIBERSORT proper requires a Stanford license; step 4 defaults to license-free alternatives (`xCell`, `EPIC`, `TIMER`) via `immunedeconv`.
- CMap/LINCS querying (step 8) supports either a local `GSE92742` download via `cmapR` or the `clue.io` API (requires a free account).

## Reproducibility
The repository contains the complete analysis code required to acquire public source data and execute the ICA workflow. Raw TCGA/GDC and GEO datasets are not redistributed; the scripts retrieve them from the original repositories and generate intermediate and derived outputs locally.

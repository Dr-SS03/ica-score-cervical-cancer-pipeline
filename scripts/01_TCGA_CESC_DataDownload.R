## =============================================================================
## TCGA-CESC Multi-Omics Data Download Pipeline
## Project: ICA Score — Cervical Cancer Multi-Omics Study
## Script:  01_TCGA_CESC_DataDownload.R
##
## Downloads:
##   1. RNA-seq: HTSeq counts + FPKM (STAR workflow, GDC harmonized)
##   2. DNA methylation: Illumina 450K array (Sesame pipeline)
##   3. Somatic mutations: MAF files (MuTect2)
##   4. Clinical: OS, PFI, FIGO stage, age, HPV status
##
## Output layout:
##   data/TCGA_CESC/
##     rna/         — RDS + CSV
##     methylation/ — RDS
##     mutations/   — RDS + CSV
##     clinical/    — RDS + CSV
##     qc/          — summary tables
##
## Tested with:
##   TCGAbiolinks >= 2.30.0
##   BiocManager   >= 1.30.22
##   R             >= 4.3
## =============================================================================

## ── 0. PACKAGE INSTALLATION ──────────────────────────────────────────────────

# Run this block once; comment out after packages are installed.
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

pkgs_bioc <- c(
  "TCGAbiolinks",   # GDC data access
  "SummarizedExperiment",
  "GenomicRanges",
  "BiocParallel"
)
pkgs_cran <- c(
  "tidyverse",      # dplyr, ggplot2, readr, etc.
  "data.table",
  "janitor",
  "here"
)

for (pkg in pkgs_bioc) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing Bioconductor package: ", pkg)
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}
for (pkg in pkgs_cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing CRAN package: ", pkg)
    install.packages(pkg)
  }
}

## ── 1. LOAD LIBRARIES ────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(tidyverse)
  library(data.table)
  library(janitor)
})

## ── 2. GLOBAL SETTINGS ───────────────────────────────────────────────────────

PROJECT     <- "TCGA-CESC"
BASE_DIR    <- file.path("data", "TCGA_CESC")
DIRS        <- c("rna", "methylation", "mutations", "clinical", "qc")

# GDC download cache — large files land here before being moved
GDC_CACHE   <- file.path(BASE_DIR, ".gdc_cache")

# Create folder structure
for (d in c(BASE_DIR, file.path(BASE_DIR, DIRS), GDC_CACHE)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Point TCGAbiolinks at our cache directory
options(TCGAbiolinks.cache.dir = GDC_CACHE)

cat("=== Output directories ready under:", BASE_DIR, "===\n")

## ── 3. HELPER: safe wrapper around GDCquery + GDCdownload + GDCprepare ───────

#' safe_gdc
#' Wraps TCGAbiolinks query → download → prepare with error handling.
#'
#' @param query_args  Named list passed to GDCquery()
#' @param label       Human-readable label for log messages
#' @return SummarizedExperiment or data.frame from GDCprepare(), or NULL on error
safe_gdc <- function(query_args, label) {
  cat("\n", strrep("─", 60), "\n")
  cat("▶ Querying GDC:", label, "\n")

  # ── Build query ──────────────────────────────────────────────────────────
  query <- tryCatch(
    do.call(GDCquery, query_args),
    error = function(e) {
      message("✗ GDCquery FAILED for [", label, "]: ", conditionMessage(e))
      return(NULL)
    }
  )
  if (is.null(query)) return(NULL)

  n_files <- nrow(getResults(query))
  cat("  → Found", n_files, "files\n")
  if (n_files == 0) {
    message("  ✗ No files found for: ", label)
    return(NULL)
  }

  # ── Download ─────────────────────────────────────────────────────────────
  cat("  → Downloading...\n")
  tryCatch(
    GDCdownload(query, method = "api", files.per.chunk = 10),
    error = function(e) {
      message("✗ GDCdownload FAILED for [", label, "]: ", conditionMessage(e))
      return(NULL)
    }
  )

  # ── Prepare ──────────────────────────────────────────────────────────────
  cat("  → Preparing data object...\n")
  result <- tryCatch(
    GDCprepare(query, save = FALSE),
    error = function(e) {
      message("✗ GDCprepare FAILED for [", label, "]: ", conditionMessage(e))
      return(NULL)
    }
  )

  if (!is.null(result)) cat("  ✓ Done:", label, "\n")
  return(result)
}

## ── 4. RNA-SEQ DATA ──────────────────────────────────────────────────────────
## GDC harmonized pipeline: STAR 2-pass → HTSeq-counts and FPKM

cat("\n\n========== BLOCK 1: RNA-SEQ ==========\n")

rna_query_args <- list(
  project                  = PROJECT,
  data.category            = "Transcriptome Profiling",
  data.type                = "Gene Expression Quantification",
  workflow.type            = "STAR - Counts",   # provides counts, FPKM, TPM
  experimental.strategy    = "RNA-Seq",
  sample.type              = "Primary Tumor"
)

rna_se <- safe_gdc(rna_query_args, "RNA-seq (STAR Counts/FPKM)")

if (!is.null(rna_se)) {

  # ── Extract count matrix ─────────────────────────────────────────────────
  counts_mat  <- assay(rna_se, "unstranded")         # raw HTSeq counts
  fpkm_mat    <- assay(rna_se, "fpkm_unstrand")      # FPKM
  # Some GDC builds may use "tpm_unstrand" — uncomment if needed:
  # tpm_mat   <- assay(rna_se, "tpm_unstrand")

  cat("  Counts matrix:", nrow(counts_mat), "genes ×", ncol(counts_mat), "samples\n")
  cat("  FPKM  matrix :", nrow(fpkm_mat),   "genes ×", ncol(fpkm_mat),   "samples\n")

  # ── Save RDS ─────────────────────────────────────────────────────────────
  saveRDS(rna_se,     file = file.path(BASE_DIR, "rna", "rna_se.rds"))
  saveRDS(counts_mat, file = file.path(BASE_DIR, "rna", "counts_matrix.rds"))
  saveRDS(fpkm_mat,   file = file.path(BASE_DIR, "rna", "fpkm_matrix.rds"))

  # ── Save CSV (gene × sample) ──────────────────────────────────────────────
  counts_df <- as.data.frame(counts_mat) %>%
    rownames_to_column("gene_id")
  fwrite(counts_df, file.path(BASE_DIR, "rna", "counts_matrix.csv"))

  fpkm_df <- as.data.frame(fpkm_mat) %>%
    rownames_to_column("gene_id")
  fwrite(fpkm_df, file.path(BASE_DIR, "rna", "fpkm_matrix.csv"))

  # ── Gene annotation table ─────────────────────────────────────────────────
  gene_info <- as.data.frame(rowData(rna_se)) %>%
    rownames_to_column("gene_id") %>%
    select(gene_id, any_of(c("gene_name", "gene_type",
                              "seqnames", "start", "end", "strand")))
  fwrite(gene_info, file.path(BASE_DIR, "rna", "gene_annotation.csv"))

  cat("  ✓ RNA-seq saved\n")

} else {
  warning("RNA-seq download failed — skipping RNA block.")
}

## ── 5. DNA METHYLATION 450K ───────────────────────────────────────────────────
## GDC pipeline: SeSAMe (replaces legacy Liftover pipeline)

cat("\n\n========== BLOCK 2: DNA METHYLATION 450K ==========\n")

meth_query_args <- list(
  project               = PROJECT,
  data.category         = "DNA Methylation",
  data.type             = "Methylation Beta Value",
  platform              = "Illumina Human Methylation 450",
  sample.type           = "Primary Tumor"
)

meth_se <- safe_gdc(meth_query_args, "DNA Methylation 450K")

if (!is.null(meth_se)) {

  cat("  Beta matrix:", nrow(meth_se), "CpGs ×", ncol(meth_se), "samples\n")

  # ── Save RDS (full SummarizedExperiment — large, ~2–4 GB) ────────────────
  saveRDS(meth_se, file = file.path(BASE_DIR, "methylation", "methylation_se.rds"))

  # ── Probe annotation ──────────────────────────────────────────────────────
  probe_info <- as.data.frame(rowData(meth_se)) %>%
    rownames_to_column("probe_id")
  fwrite(probe_info, file.path(BASE_DIR, "methylation", "probe_annotation.csv"))

  cat("  ✓ Methylation saved (beta values as SummarizedExperiment)\n")
  cat("  NOTE: Full beta matrix CSV is ~10 GB; load via readRDS for downstream use.\n")

} else {
  warning("Methylation download failed — skipping methylation block.")
}

## ── 6. SOMATIC MUTATIONS (MAF) ───────────────────────────────────────────────
## MuTect2 variant calls, masked — recommended for downstream analysis

cat("\n\n========== BLOCK 3: SOMATIC MUTATIONS (MAF) ==========\n")

maf_query_args <- list(
  project               = PROJECT,
  data.category         = "Simple Nucleotide Variation",
  data.type             = "Masked Somatic Mutation",
  workflow.type         = "Aliquot Ensemble Somatic Variant Merging and Masking",
  sample.type           = "Primary Tumor"
)

maf_raw <- safe_gdc(maf_query_args, "Somatic Mutations (MAF, MuTect2 masked)")

if (!is.null(maf_raw)) {

  # GDCprepare returns a data.frame for MAF data
  maf_df <- as.data.frame(maf_raw)
  cat("  MAF rows:", nrow(maf_df), "\n")
  cat("  Unique tumour samples:", n_distinct(maf_df$Tumor_Sample_Barcode), "\n")
  cat("  Columns:", ncol(maf_df), "\n")

  saveRDS(maf_df, file = file.path(BASE_DIR, "mutations", "maf_data.rds"))
  fwrite(maf_df,  file.path(BASE_DIR, "mutations", "maf_data.csv"))

  # ── Per-sample mutation burden summary ────────────────────────────────────
  tmb_summary <- maf_df %>%
    count(Tumor_Sample_Barcode, name = "n_mutations") %>%
    arrange(desc(n_mutations))
  fwrite(tmb_summary, file.path(BASE_DIR, "mutations", "tmb_per_sample.csv"))

  cat("  ✓ MAF saved\n")

} else {
  warning("MAF download failed — skipping mutations block.")
}

## ── 7. CLINICAL DATA ─────────────────────────────────────────────────────────
## Combines GDC clinical XML + curated indexed clinical (TCGAbiolinks)

cat("\n\n========== BLOCK 4: CLINICAL DATA ==========\n")

# ── 7a. Indexed / curated clinical data (recommended) ────────────────────────
cat("  Fetching indexed clinical data...\n")

clinical_indexed <- tryCatch({
  GDCquery_clinic(project = PROJECT, type = "clinical")
}, error = function(e) {
  message("  ✗ GDCquery_clinic failed: ", conditionMessage(e))
  NULL
})

# ── 7b. Curated TCGA endpoint data (OS, PFI, DFI, DSS) ───────────────────────
# Leverages TCGAbiolinks' built-in curated survival data
cat("  Fetching curated survival endpoints (Liu et al. 2018)...\n")

survival_data <- tryCatch({
  TCGAquery_survival(data     = clinical_indexed,
                     clinical = clinical_indexed)
}, error = function(e) {
  # Fallback: use the bundled curated dataset
  message("  ✗ TCGAquery_survival failed — trying TCGAbiolinks::TCGAquery_subtype\n")
  NULL
})

# If TCGAquery_survival is unavailable in your TCGAbiolinks version, use the
# curated clinical data directly:
if (is.null(survival_data) && !is.null(clinical_indexed)) {
  # Select relevant survival / covariate columns
  surv_cols <- c(
    "bcr_patient_barcode",
    "vital_status",
    "days_to_death",
    "days_to_last_follow_up",
    "ajcc_pathologic_tumor_stage",      # maps to FIGO stage for CESC
    "clinical_stage",
    "age_at_initial_pathologic_diagnosis",
    "race",
    "histological_type"
  )
  existing_cols <- intersect(surv_cols, colnames(clinical_indexed))
  survival_data <- clinical_indexed %>% select(all_of(existing_cols))
}

# ── 7c. Supplementary: TCGA subtype / HPV status ─────────────────────────────
# TCGAbiolinks ships curated molecular subtype data for CESC from
# Cancer Genome Atlas Research Network, Nature 2017.
cat("  Fetching molecular subtype data (HPV status)...\n")

subtype_data <- tryCatch({
  TCGAquery_subtype(tumor = "CESC")
}, error = function(e) {
  message("  ✗ TCGAquery_subtype failed: ", conditionMessage(e))
  NULL
})

# ── 7d. Merge clinical components ────────────────────────────────────────────
cat("  Merging clinical components...\n")

if (!is.null(clinical_indexed)) {

  # Build OS and PFI endpoints manually if needed
  clinical_clean <- clinical_indexed %>%
    clean_names() %>%
    mutate(
      patient_id = bcr_patient_barcode,

      # Overall Survival
      os_status = case_when(
        vital_status == "Dead"  ~ 1,
        vital_status == "Alive" ~ 0,
        TRUE                    ~ NA_real_
      ),
      os_days = case_when(
        vital_status == "Dead"  ~ as.numeric(days_to_death),
        vital_status == "Alive" ~ as.numeric(days_to_last_follow_up),
        TRUE                    ~ NA_real_
      ),

      # Progression-Free Interval (PFI) — approximate from recurrence fields
      # Full PFI requires additional event columns; flag for manual review
      pfi_days   = as.numeric(days_to_last_follow_up),

      # Age at diagnosis
      age_dx = as.numeric(age_at_initial_pathologic_diagnosis),

      # FIGO stage — CESC uses clinical_stage
      figo_stage = coalesce(clinical_stage,
                            ajcc_pathologic_tumor_stage)
    )

  # Merge HPV / subtype data
  if (!is.null(subtype_data)) {
    subtype_clean <- subtype_data %>%
      clean_names() %>%
      rename(patient_id = patient) %>%
      select(patient_id,
             any_of(c("subtype",           # HPV+ / HPV-
                      "hpv_status_ish",
                      "hpv_status_p16",
                      "tumor_histological_subtype")))

    clinical_merged <- left_join(clinical_clean, subtype_clean,
                                  by = "patient_id")
  } else {
    clinical_merged <- clinical_clean
    warning("Subtype/HPV data unavailable — HPV columns will be absent.")
  }

  # ── Key variables summary ─────────────────────────────────────────────────
  key_vars <- c("patient_id", "os_status", "os_days", "pfi_days",
                "figo_stage", "age_dx",
                intersect(c("subtype", "hpv_status_ish", "hpv_status_p16"),
                          colnames(clinical_merged)))

  clinical_final <- clinical_merged %>%
    select(all_of(key_vars), everything())

  saveRDS(clinical_final,    file.path(BASE_DIR, "clinical", "clinical_merged.rds"))
  saveRDS(clinical_indexed,  file.path(BASE_DIR, "clinical", "clinical_raw.rds"))
  fwrite(clinical_final,     file.path(BASE_DIR, "clinical", "clinical_merged.csv"))
  fwrite(clinical_indexed,   file.path(BASE_DIR, "clinical", "clinical_raw.csv"))

  if (!is.null(subtype_data)) {
    saveRDS(subtype_data, file.path(BASE_DIR, "clinical", "subtype_hpv.rds"))
    fwrite(subtype_data,  file.path(BASE_DIR, "clinical", "subtype_hpv.csv"))
  }

  cat("  ✓ Clinical data saved (", nrow(clinical_final), "patients)\n")

} else {
  warning("Clinical data download failed — skipping clinical block.")
}

## ── 8. DATA SUMMARY QC ───────────────────────────────────────────────────────

cat("\n\n========== BLOCK 5: QC SUMMARY ==========\n")

qc_report <- list()

# ── RNA-seq QC ────────────────────────────────────────────────────────────────
if (exists("rna_se") && !is.null(rna_se)) {

  rna_qc <- data.frame(
    Data_Type   = "RNA-seq (counts)",
    n_samples   = ncol(rna_se),
    n_features  = nrow(rna_se),
    coldata_cols = ncol(colData(rna_se)),
    median_lib_size = median(colSums(counts_mat), na.rm = TRUE),
    n_zero_genes = sum(rowSums(counts_mat) == 0),
    stringsAsFactors = FALSE
  )
  qc_report[["rna"]] <- rna_qc

  cat("\n[RNA-seq]\n")
  cat("  Samples   :", rna_qc$n_samples, "\n")
  cat("  Genes     :", rna_qc$n_features, "\n")
  cat("  Median lib:", formatC(rna_qc$median_lib_size, format = "d", big.mark = ","), "\n")
  cat("  Zero-count genes:", rna_qc$n_zero_genes, "\n")
}

# ── Methylation QC ────────────────────────────────────────────────────────────
if (exists("meth_se") && !is.null(meth_se)) {

  beta_vals <- assay(meth_se)
  meth_qc <- data.frame(
    Data_Type     = "Methylation 450K",
    n_samples     = ncol(meth_se),
    n_probes      = nrow(meth_se),
    pct_na        = round(100 * mean(is.na(beta_vals)), 2),
    median_beta   = round(median(beta_vals, na.rm = TRUE), 3),
    stringsAsFactors = FALSE
  )
  qc_report[["methylation"]] <- meth_qc

  cat("\n[Methylation 450K]\n")
  cat("  Samples  :", meth_qc$n_samples, "\n")
  cat("  Probes   :", meth_qc$n_probes, "\n")
  cat("  % NA     :", meth_qc$pct_na, "\n")
  cat("  Median β :", meth_qc$median_beta, "\n")
}

# ── Mutations QC ──────────────────────────────────────────────────────────────
if (exists("maf_df") && !is.null(maf_df)) {

  mut_qc <- data.frame(
    Data_Type     = "Somatic Mutations (MAF)",
    n_mutations   = nrow(maf_df),
    n_samples     = n_distinct(maf_df$Tumor_Sample_Barcode),
    median_tmb    = round(median(tmb_summary$n_mutations), 1),
    max_tmb       = max(tmb_summary$n_mutations),
    pct_snv       = round(100 * mean(maf_df$Variant_Type == "SNP", na.rm = TRUE), 2),
    stringsAsFactors = FALSE
  )
  qc_report[["mutations"]] <- mut_qc

  # Variant classification breakdown
  variant_class_tbl <- maf_df %>%
    count(Variant_Classification, sort = TRUE) %>%
    mutate(pct = round(100 * n / nrow(maf_df), 2))

  cat("\n[Somatic Mutations]\n")
  cat("  Total mutations:", mut_qc$n_mutations, "\n")
  cat("  Tumour samples :", mut_qc$n_samples, "\n")
  cat("  Median TMB     :", mut_qc$median_tmb, "\n")
  cat("  Max TMB        :", mut_qc$max_tmb, "\n")
  cat("  % SNVs         :", mut_qc$pct_snv, "\n")
  cat("  Variant classes:\n")
  print(variant_class_tbl, n = 15)

  fwrite(variant_class_tbl,
         file.path(BASE_DIR, "qc", "variant_class_breakdown.csv"))
}

# ── Clinical QC ───────────────────────────────────────────────────────────────
if (exists("clinical_final") && !is.null(clinical_final)) {

  clin_qc <- data.frame(
    Data_Type   = "Clinical",
    n_patients  = nrow(clinical_final),
    n_events_os = sum(clinical_final$os_status == 1, na.rm = TRUE),
    median_os   = round(median(clinical_final$os_days, na.rm = TRUE), 1),
    pct_na_os   = round(100 * mean(is.na(clinical_final$os_days)), 2),
    pct_na_figo = round(100 * mean(is.na(clinical_final$figo_stage) |
                                   clinical_final$figo_stage == ""), 2),
    stringsAsFactors = FALSE
  )
  qc_report[["clinical"]] <- clin_qc

  cat("\n[Clinical]\n")
  cat("  Patients       :", clin_qc$n_patients, "\n")
  cat("  OS events      :", clin_qc$n_events_os, "\n")
  cat("  Median OS (d)  :", clin_qc$median_os, "\n")
  cat("  % NA OS days   :", clin_qc$pct_na_os, "\n")
  cat("  % NA FIGO stage:", clin_qc$pct_na_figo, "\n")

  # FIGO stage distribution
  if ("figo_stage" %in% colnames(clinical_final)) {
    figo_tbl <- clinical_final %>%
      count(figo_stage, sort = TRUE)
    cat("\n  FIGO stage distribution:\n")
    print(figo_tbl, n = 20)
    fwrite(figo_tbl, file.path(BASE_DIR, "qc", "figo_stage_distribution.csv"))
  }

  # HPV status distribution (if available)
  hpv_col <- intersect(c("subtype", "hpv_status_ish", "hpv_status_p16"),
                       colnames(clinical_final))[1]
  if (!is.na(hpv_col)) {
    hpv_tbl <- clinical_final %>% count(.data[[hpv_col]], sort = TRUE)
    cat("\n  HPV status (", hpv_col, "):\n")
    print(hpv_tbl)
    fwrite(hpv_tbl, file.path(BASE_DIR, "qc", "hpv_status_distribution.csv"))
  }
}

# ── Save combined QC summary ───────────────────────────────────────────────────
qc_combined <- bind_rows(qc_report)
fwrite(qc_combined, file.path(BASE_DIR, "qc", "qc_summary.csv"))
saveRDS(qc_combined, file.path(BASE_DIR, "qc", "qc_summary.rds"))

cat("\n\n========== SAMPLE OVERLAP CHECK ==========\n")

# Identify patients with all 4 data types
get_patients <- function(obj, type) {
  if (is.null(obj)) return(character(0))
  if (type == "se") {
    barcodes <- colnames(obj)
    # GDC barcodes are TCGA-XX-XXXX-XX-... → take first 12 chars for patient ID
    return(unique(substr(barcodes, 1, 12)))
  }
  if (type == "maf") {
    return(unique(substr(obj$Tumor_Sample_Barcode, 1, 12)))
  }
  if (type == "clin") {
    return(unique(obj$patient_id))
  }
}

rna_pts   <- if (exists("rna_se"))        get_patients(rna_se,        "se")   else character(0)
meth_pts  <- if (exists("meth_se"))       get_patients(meth_se,       "se")   else character(0)
maf_pts   <- if (exists("maf_df"))        get_patients(maf_df,        "maf")  else character(0)
clin_pts  <- if (exists("clinical_final")) get_patients(clinical_final,"clin") else character(0)

overlap_summary <- data.frame(
  DataType      = c("RNA-seq", "Methylation", "Mutations (MAF)", "Clinical"),
  n_patients    = c(length(rna_pts), length(meth_pts),
                    length(maf_pts), length(clin_pts))
)
cat("\nPer-modality patient counts:\n")
print(overlap_summary)

# 4-way overlap
all_pts <- Reduce(intersect,
                  Filter(function(x) length(x) > 0,
                         list(rna_pts, meth_pts, maf_pts, clin_pts)))
cat("\nPatients with ALL 4 data types:", length(all_pts), "\n")

fwrite(overlap_summary, file.path(BASE_DIR, "qc", "modality_patient_counts.csv"))
write(all_pts, file.path(BASE_DIR, "qc", "complete_cases_4modality.txt"),
      ncolumns = 1)

## ── 9. SESSION INFO ──────────────────────────────────────────────────────────

cat("\n\n========== SESSION INFO ==========\n")
writeLines(
  capture.output(sessionInfo()),
  file.path(BASE_DIR, "qc", "session_info.txt")
)
sessionInfo()

cat("\n\n✓ ALL DONE. Data saved under:", normalizePath(BASE_DIR), "\n")
cat("  Next step: Run 02_EpigeneticScoring.R\n\n")

## =============================================================================
## QUICK TROUBLESHOOTING NOTES
##
## 1. GDCdownload timeout
##    → Increase timeout: options(timeout = 3600)
##    → Retry with method = "client" instead of "api"
##
## 2. "Token not provided" errors on GDC controlled-access data
##    → TCGA-CESC RNA/Meth/MAF open-access data does NOT need a token.
##    → If you hit auth errors, verify your query uses open-access data types.
##
## 3. Methylation 450K matrix is very large (~10 GB uncompressed)
##    → Run on a machine with ≥ 32 GB RAM, or on Colab with high-RAM runtime.
##    → Alternatively, download in batches using:
##        barcode_chunks <- split(all_barcodes, ceiling(seq_along(all_barcodes)/50))
##
## 4. TCGAquery_subtype column name changes
##    → Inspect colnames(subtype_data) directly if HPV merge fails.
##    → The relevant column is typically "subtype" encoding "HPV-positive" / "HPV-negative"
##    → Source: TCGA CESC Nature 2017 supplementary table
##
## 5. GDC API rate limits
##    → If you see HTTP 503 errors, increase files.per.chunk to 5 and retry.
##
## =============================================================================

## =============================================================================
## ICA Score Pipeline — Step 6: Survival & Clinical Correlation Analysis
## Script: 06_SurvivalAnalysis.R
##
## Validates Hypothesis 5: ICA Score outperforms TMB and PD-L1 in
## predicting immunotherapy response / survival
##
## Analyses:
##   A. Kaplan-Meier curves: ICA Score tertiles (OS + PFI)
##   B. Log-rank test + median survival
##   C. Univariate Cox regression: ICA, TMB, PD-L1, individual axes
##   D. Multivariate Cox: ICA Score + FIGO stage + age + HPV status
##   E. C-index comparison: ICA vs. TMB vs. PD-L1
##   F. ICA State survival (4 ICA states)
##   G. Forest plot of Cox hazard ratios
##
## Inputs:
##   data/TCGA_CESC/scores/ica/ica_clusters.rds
##   data/TCGA_CESC/scores/immune/single_gene_immune_markers.csv
##   data/TCGA_CESC/mutations/tmb_maftools.csv  (or tmb_per_sample.csv)
##
## Outputs → data/TCGA_CESC/survival/
##   km_plots/           — KM PDFs
##   cox_univariate.csv
##   cox_multivariate.csv
##   cindex_comparison.csv
##   survival_summary.csv
## =============================================================================

## ── 0. PACKAGES ──────────────────────────────────────────────────────────────

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
pkgs_cran <- c("survival", "survminer", "tidyverse", "data.table",
               "ggpubr", "RColorBrewer", "forestplot", "broom",
               "pROC", "timeROC")
for (p in pkgs_cran) if (!requireNamespace(p, quietly=TRUE)) install.packages(p)

suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(tidyverse)
  library(data.table)
  library(ggpubr)
  library(broom)
  library(pROC)
})

## ── 1. PATHS ─────────────────────────────────────────────────────────────────

BASE_DIR <- file.path("data", "TCGA_CESC")
OUT_DIR  <- file.path(BASE_DIR, "survival")
KM_DIR   <- file.path(OUT_DIR, "km_plots")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(KM_DIR,  recursive = TRUE, showWarnings = FALSE)

## ── 2. LOAD DATA ─────────────────────────────────────────────────────────────

cat("Loading ICA score data...\n")
ica_df <- readRDS(file.path(BASE_DIR, "scores", "ica", "ica_clusters.rds"))
cat("  Samples:", nrow(ica_df), "\n")

# Load TMB
tmb_path <- file.path(BASE_DIR, "mutations", "tmb_maftools.csv")
if (!file.exists(tmb_path))
  tmb_path <- file.path(BASE_DIR, "mutations", "tmb_per_sample.csv")

if (file.exists(tmb_path)) {
  tmb_df <- fread(tmb_path) %>%
    mutate(patient_id = substr(Tumor_Sample_Barcode, 1, 12)) %>%
    rename(TMB = total_perMB) %>%
    select(patient_id, TMB) %>%
    distinct(patient_id, .keep_all = TRUE)
} else {
  tmb_df <- data.frame(patient_id = ica_df$patient_id, TMB = NA_real_)
  message("TMB file not found — TMB column will be NA")
}

# Load PD-L1 (CD274) from single-gene markers
pdl1_path <- file.path(BASE_DIR, "scores", "immune", "single_gene_immune_markers.csv")
if (file.exists(pdl1_path)) {
  pdl1_df <- fread(pdl1_path) %>%
    select(patient_id, CD274) %>%
    rename(PD_L1_expr = CD274)
} else {
  pdl1_df <- data.frame(patient_id = ica_df$patient_id, PD_L1_expr = NA_real_)
}

# Merge all
surv_df <- ica_df %>%
  left_join(tmb_df,  by = "patient_id") %>%
  left_join(pdl1_df, by = "patient_id") %>%
  filter(!is.na(os_status), !is.na(os_days), os_days > 0) %>%
  mutate(
    # Survival objects
    OS_months  = os_days / 30.44,
    PFI_months = pfi_days / 30.44,

    # Binarize biomarkers at median (consistent with TCGA practice)
    TMB_High   = if_else(!is.na(TMB),   TMB   >= median(TMB,        na.rm=TRUE), NA),
    PDL1_High  = if_else(!is.na(PD_L1_expr), PD_L1_expr >= median(PD_L1_expr, na.rm=TRUE), NA),

    # Standardize continuous vars for Cox
    ICA_z      = scale(ICA_Score)[,1],
    TMB_z      = scale(log1p(TMB))[,1],
    PDL1_z     = scale(PD_L1_expr)[,1],
    age_z      = scale(age_dx)[,1]
  )

cat("  Survival-complete samples:", nrow(surv_df), "\n")
cat("  OS events:", sum(surv_df$os_status == 1, na.rm=TRUE), "\n")

## ── 3. HELPER: KM PLOT FUNCTION ──────────────────────────────────────────────

plot_km <- function(surv_obj, group_var, data, title,
                    palette = "jco", file_name = NULL,
                    risk_table = TRUE, conf_int = FALSE) {

  fit <- survfit(surv_obj ~ data[[group_var]], data = data)
  names(fit$strata) <- gsub(".*=", "", names(fit$strata))

  p <- ggsurvplot(
    fit,
    data            = data,
    pval            = TRUE,
    pval.method     = TRUE,
    conf.int        = conf_int,
    risk.table      = risk_table,
    risk.table.height = 0.28,
    palette         = palette,
    ggtheme         = theme_bw(base_size = 12),
    title           = title,
    xlab            = "Time (months)",
    ylab            = "Survival Probability",
    legend.title    = group_var,
    break.time.by   = 12,
    surv.median.line = "hv"
  )

  if (!is.null(file_name)) {
    pdf(file.path(KM_DIR, file_name), width = 8, height = 8)
    print(p)
    dev.off()
    cat("  ✓ KM plot saved:", file_name, "\n")
  }
  return(p)
}

## ── 4. KAPLAN-MEIER CURVES ───────────────────────────────────────────────────

cat("\nGenerating Kaplan-Meier curves...\n")

os_surv  <- Surv(surv_df$OS_months,  surv_df$os_status)

# 4a. ICA Tertile — OS
plot_km(os_surv, "ICA_Tertile", surv_df,
        title     = "Overall Survival by ICA Score Tertile\nTCGA-CESC",
        palette   = c("#4575B4","#FEE090","#D73027"),
        file_name = "KM_OS_ICA_tertile.pdf")

# 4b. ICA Binary — OS
plot_km(os_surv, "ICA_Binary", surv_df,
        title     = "Overall Survival: ICA High vs. Low\nTCGA-CESC",
        palette   = c("#D73027","#4575B4"),
        file_name = "KM_OS_ICA_binary.pdf")

# 4c. ICA State (4-state) — OS
plot_km(os_surv, "ICA_State", surv_df,
        title     = "Overall Survival by ICA State\nTCGA-CESC",
        palette   = c("#D73027","#FC8D59","#4575B4","#91BFDB"),
        file_name = "KM_OS_ICA_state.pdf")

# 4d. TMB — OS
if (any(!is.na(surv_df$TMB_High))) {
  plot_km(os_surv, "TMB_High", surv_df,
          title   = "Overall Survival: TMB High vs. Low",
          palette = c("#D73027","#4575B4"),
          file_name = "KM_OS_TMB.pdf")
}

# 4e. PD-L1 — OS
if (any(!is.na(surv_df$PDL1_High))) {
  plot_km(os_surv, "PDL1_High", surv_df,
          title   = "Overall Survival: PD-L1 High vs. Low",
          palette = c("#D73027","#4575B4"),
          file_name = "KM_OS_PDL1.pdf")
}

# 4f. Individual axes — OS
for (axis in c("Epi_Tertile","DDR_Tertile","Immune_Tertile")) {
  if (axis %in% colnames(surv_df)) {
    plot_km(os_surv, axis, surv_df,
            title     = paste("Overall Survival:", axis),
            file_name = paste0("KM_OS_", axis, ".pdf"))
  }
}

# 4g. PFI if available
if (!is.null(surv_df$PFI_months) && any(!is.na(surv_df$PFI_months))) {
  pfi_surv_df <- surv_df %>% filter(!is.na(PFI_months), PFI_months > 0)
  pfi_surv    <- Surv(pfi_surv_df$PFI_months, pfi_surv_df$os_status)  # use OS event as proxy

  plot_km(pfi_surv, "ICA_Tertile", pfi_surv_df,
          title     = "Progression-Free Interval by ICA Tertile",
          palette   = c("#4575B4","#FEE090","#D73027"),
          file_name = "KM_PFI_ICA_tertile.pdf")
}

## ── 5. UNIVARIATE COX REGRESSION ─────────────────────────────────────────────

cat("\nRunning univariate Cox regression...\n")

cox_vars <- list(
  ICA_Score      = "ICA_z",
  Epigenetic     = "Epi_z",
  DDR_Axis       = "DDR_z",
  Immune         = "Imm_z",
  TMB            = "TMB_z",
  PD_L1          = "PDL1_z",
  Age            = "age_z"
)
# Add z-scored axis scores if not already present
if (!"Epi_z" %in% colnames(surv_df))
  surv_df$Epi_z <- scale(surv_df$Epigenetic_Score)[,1]
if (!"DDR_z" %in% colnames(surv_df))
  surv_df$DDR_z <- scale(surv_df$DDR_Axis_Score)[,1]
if (!"Imm_z" %in% colnames(surv_df))
  surv_df$Imm_z <- scale(surv_df$Immune_Score)[,1]

uni_cox_results <- lapply(names(cox_vars), function(var_name) {
  col <- cox_vars[[var_name]]
  if (!col %in% colnames(surv_df)) return(NULL)
  if (all(is.na(surv_df[[col]]))) return(NULL)

  fit <- tryCatch(
    coxph(Surv(OS_months, os_status) ~ surv_df[[col]], data = surv_df),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)

  tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    mutate(Variable = var_name,
           n = sum(!is.na(surv_df[[col]]) & !is.na(surv_df$os_status)))
})

uni_cox_df <- bind_rows(uni_cox_results) %>%
  select(Variable, n, estimate, conf.low, conf.high, p.value) %>%
  rename(HR = estimate, HR_low = conf.low, HR_high = conf.high) %>%
  mutate(p_adj = p.adjust(p.value, method = "BH"),
         Significant = p_adj < 0.05)

fwrite(uni_cox_df, file.path(OUT_DIR, "cox_univariate.csv"))
cat("\nUnivariate Cox results:\n")
print(uni_cox_df %>% mutate(across(where(is.numeric), ~round(., 3))), n=20)

## ── 6. MULTIVARIATE COX REGRESSION ──────────────────────────────────────────

cat("\nRunning multivariate Cox regression...\n")

# Model 1: ICA Score + clinical
multi_formula_ica <- as.formula(
  "Surv(OS_months, os_status) ~ ICA_z + age_z + figo_stage"
)

# Add HPV if available
hpv_col <- intersect(c("subtype","hpv_status_ish"), colnames(surv_df))[1]
if (!is.na(hpv_col) && any(!is.na(surv_df[[hpv_col]]))) {
  multi_formula_ica <- update(multi_formula_ica,
                               paste(". ~ . +", hpv_col))
}

multi_cox_ica <- tryCatch(
  coxph(multi_formula_ica, data = surv_df),
  error = function(e) {
    message("Multivariate ICA Cox failed: ", e$message)
    coxph(Surv(OS_months, os_status) ~ ICA_z + age_z, data = surv_df)
  }
)

# Model 2: TMB + clinical
multi_cox_tmb <- tryCatch(
  coxph(Surv(OS_months, os_status) ~ TMB_z + age_z + figo_stage, data = surv_df),
  error = function(e) NULL
)

# Model 3: PD-L1 + clinical
multi_cox_pdl1 <- tryCatch(
  coxph(Surv(OS_months, os_status) ~ PDL1_z + age_z + figo_stage, data = surv_df),
  error = function(e) NULL
)

# Model 4: ICA + TMB + PD-L1 + clinical
multi_cox_full <- tryCatch(
  coxph(Surv(OS_months, os_status) ~ ICA_z + TMB_z + PDL1_z + age_z + figo_stage,
        data = surv_df),
  error = function(e) NULL
)

# Tidy and save
multi_results <- list(
  ICA_Model  = if (!is.null(multi_cox_ica))  tidy(multi_cox_ica,  exponentiate=TRUE, conf.int=TRUE) %>% mutate(Model="ICA+Clinical"),
  TMB_Model  = if (!is.null(multi_cox_tmb))  tidy(multi_cox_tmb,  exponentiate=TRUE, conf.int=TRUE) %>% mutate(Model="TMB+Clinical"),
  PDL1_Model = if (!is.null(multi_cox_pdl1)) tidy(multi_cox_pdl1, exponentiate=TRUE, conf.int=TRUE) %>% mutate(Model="PD-L1+Clinical"),
  Full_Model = if (!is.null(multi_cox_full)) tidy(multi_cox_full,  exponentiate=TRUE, conf.int=TRUE) %>% mutate(Model="Full")
)
multi_cox_df <- bind_rows(Filter(Negate(is.null), multi_results))
fwrite(multi_cox_df, file.path(OUT_DIR, "cox_multivariate.csv"))
cat("✓ Multivariate Cox results saved\n")

## ── 7. C-INDEX COMPARISON (H5 VALIDATION) ────────────────────────────────────
## Compare discriminative power: ICA Score vs. TMB vs. PD-L1

cat("\nComputing C-index (Harrell's concordance index)...\n")

calc_cindex <- function(predictor_col, data = surv_df, label = "") {
  d <- data %>% filter(!is.na(.data[[predictor_col]]))
  if (nrow(d) < 30) return(NULL)
  fit <- coxph(Surv(OS_months, os_status) ~ d[[predictor_col]], data = d)
  ci  <- concordance(fit)
  data.frame(
    Predictor = label,
    C_index   = round(ci$concordance, 3),
    SE        = round(sqrt(ci$var), 3),
    n         = nrow(d)
  )
}

cindex_results <- bind_rows(
  calc_cindex("ICA_z",   label = "ICA Score"),
  calc_cindex("Epi_z",   label = "Epigenetic Score"),
  calc_cindex("DDR_z",   label = "DDR Axis Score"),
  calc_cindex("Imm_z",   label = "Immune Score"),
  calc_cindex("TMB_z",   label = "TMB"),
  calc_cindex("PDL1_z",  label = "PD-L1 Expression")
) %>% arrange(desc(C_index))

fwrite(cindex_results, file.path(OUT_DIR, "cindex_comparison.csv"))
cat("\nC-index comparison (H5 validation):\n")
print(cindex_results)

## ── 8. FOREST PLOT ───────────────────────────────────────────────────────────

tryCatch({
  forest_df <- uni_cox_df %>%
    filter(!is.na(HR)) %>%
    mutate(
      label = sprintf("%s (HR=%.2f, 95%% CI %.2f–%.2f, p=%.3f)",
                      Variable, HR, HR_low, HR_high, p.value)
    )

  p_forest <- ggplot(forest_df, aes(x = HR, y = reorder(Variable, HR),
                                     xmin = HR_low, xmax = HR_high,
                                     color = Significant)) +
    geom_pointrange(size = 0.8) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
    scale_color_manual(values = c("TRUE" = "#D73027", "FALSE" = "grey60")) +
    scale_x_log10() +
    theme_bw(base_size = 12) +
    labs(title = "Univariate Cox Hazard Ratios — Overall Survival",
         subtitle = "TCGA-CESC | Continuous predictors (z-scored)",
         x = "Hazard Ratio (log scale)",
         y = NULL,
         color = "FDR < 0.05")

  ggsave(file.path(OUT_DIR, "forest_plot_univariate.pdf"),
         p_forest, width = 9, height = 6)
  cat("✓ Forest plot saved\n")
}, error = function(e) message("Forest plot failed: ", e$message))

## ── 9. C-INDEX BARPLOT ───────────────────────────────────────────────────────

tryCatch({
  p_cindex <- ggplot(cindex_results, aes(x = reorder(Predictor, C_index),
                                          y = C_index,
                                          fill = Predictor == "ICA Score")) +
    geom_col(color = "white") +
    geom_errorbar(aes(ymin = C_index - 1.96*SE, ymax = C_index + 1.96*SE),
                  width = 0.3) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
    coord_flip() +
    scale_fill_manual(values = c("TRUE" = "#D73027", "FALSE" = "#4575B4"),
                      guide = "none") +
    scale_y_continuous(limits = c(0.4, 1)) +
    theme_bw(base_size = 12) +
    labs(title = "Predictive Performance Comparison",
         subtitle = "Harrell C-index for Overall Survival (TCGA-CESC)",
         x = NULL, y = "C-index (95% CI)")

  ggsave(file.path(OUT_DIR, "cindex_comparison_barplot.pdf"),
         p_cindex, width = 8, height = 5)
  cat("✓ C-index barplot saved\n")
}, error = function(e) message("C-index plot failed: ", e$message))

## ── 10. CLINICAL CORRELATIONS ────────────────────────────────────────────────

cat("\nComputing clinical variable correlations...\n")

# ICA Score vs. FIGO stage
tryCatch({
  stage_df <- surv_df %>% filter(!is.na(figo_stage), figo_stage != "")
  p_stage <- ggplot(stage_df, aes(x = figo_stage, y = ICA_Score,
                                   fill = figo_stage)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width=0.2, size=0.6, alpha=0.4) +
    stat_compare_means(method = "kruskal.test", label.y.npc = 0.95) +
    theme_bw(base_size=11) +
    theme(axis.text.x = element_text(angle=30,hjust=1), legend.position="none") +
    labs(title="ICA Score vs. FIGO Stage", x=NULL, y="ICA Score")

  ggsave(file.path(OUT_DIR, "ICA_vs_FIGO_stage.pdf"), p_stage, width=8, height=5)
}, error = function(e) message("Stage plot failed: ", e$message))

# ICA Score vs. HPV status
tryCatch({
  hpv_col <- intersect(c("subtype","hpv_status_ish"), colnames(surv_df))[1]
  if (!is.na(hpv_col)) {
    hpv_df <- surv_df %>% filter(!is.na(.data[[hpv_col]]))
    p_hpv  <- ggplot(hpv_df, aes(x = .data[[hpv_col]], y = ICA_Score,
                                   fill = .data[[hpv_col]])) +
      geom_boxplot(outlier.shape=NA) +
      geom_jitter(width=0.2, size=0.6, alpha=0.4) +
      stat_compare_means(method="wilcox.test") +
      theme_bw(base_size=11) +
      theme(legend.position="none") +
      labs(title=paste("ICA Score vs.", hpv_col), x=NULL, y="ICA Score")

    ggsave(file.path(OUT_DIR, "ICA_vs_HPV_status.pdf"), p_hpv, width=6, height=5)
  }
}, error = function(e) message("HPV plot failed: ", e$message))

## ── 11. SUMMARY TABLE ────────────────────────────────────────────────────────

surv_summary <- surv_df %>%
  group_by(ICA_Tertile) %>%
  summarise(
    n            = n(),
    n_events     = sum(os_status, na.rm=TRUE),
    median_OS    = round(median(OS_months, na.rm=TRUE), 1),
    median_ICA   = round(median(ICA_Score, na.rm=TRUE), 3),
    .groups = "drop"
  )
fwrite(surv_summary, file.path(OUT_DIR, "survival_summary.csv"))

cat("\n========== SURVIVAL ANALYSIS SUMMARY ==========\n")
print(surv_summary)
cat("\nC-index Ranking:\n")
print(cindex_results)
cat("\n✓ Step 6 complete. Outputs in:", normalizePath(OUT_DIR), "\n")
cat("  Next: Run 07_MutSig_Neoantigen.R\n\n")

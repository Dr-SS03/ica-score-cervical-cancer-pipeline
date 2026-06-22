## =============================================================================
## ICA Score Pipeline — Step 5: ICA Score Computation & Tumor Stratification
## Script: 05_ICAScore_Clustering.R
##
## Computes:
##   A. ICA Score = w1*Epigenetic + w2*DDR + w3*Immune
##      Weights via: (i) equal weighting, (ii) LASSO/elastic net, (iii) PCA
##   B. Unsupervised clustering: k-means, hierarchical, NMF
##   C. Consensus clustering (ConsensusClusterPlus) for cluster stability
##   D. Cluster annotation and ICA state labeling
##
## Inputs:
##   data/TCGA_CESC/scores/epigenetic/epigenetic_axis_score.rds
##   data/TCGA_CESC/scores/ddr/ddr_axis_score.rds
##   data/TCGA_CESC/scores/immune/immune_axis_score.rds
##   data/TCGA_CESC/clinical/clinical_merged.rds
##
## Outputs → data/TCGA_CESC/scores/ica/
##   ica_score_all_samples.rds / .csv
##   ica_clusters.rds / .csv
##   nmf_result.rds
##   consensus_cluster_result.rds
## =============================================================================

## ── 0. PACKAGES ──────────────────────────────────────────────────────────────

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

pkgs_bioc <- c("ConsensusClusterPlus", "NMF", "ComplexHeatmap")
pkgs_cran <- c("tidyverse", "data.table", "glmnet", "cluster",
               "factoextra", "ggpubr", "RColorBrewer", "circlize",
               "pheatmap", "ggrepel", "umap")

for (p in pkgs_bioc) if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p, ask=FALSE)
for (p in pkgs_cran) if (!requireNamespace(p, quietly=TRUE)) install.packages(p)

suppressPackageStartupMessages({
  library(ConsensusClusterPlus)
  library(NMF)
  library(tidyverse)
  library(data.table)
  library(glmnet)
  library(cluster)
  library(factoextra)
  library(pheatmap)
  library(ggpubr)
  library(ggrepel)
})

## ── 1. PATHS ─────────────────────────────────────────────────────────────────

BASE_DIR <- file.path("data", "TCGA_CESC")
OUT_DIR  <- file.path(BASE_DIR, "scores", "ica")
PLOT_DIR <- file.path(OUT_DIR, "plots")
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

## ── 2. LOAD AXIS SCORES ──────────────────────────────────────────────────────

cat("Loading axis scores...\n")

epi_df  <- readRDS(file.path(BASE_DIR, "scores", "epigenetic", "epigenetic_axis_score.rds"))
ddr_df  <- readRDS(file.path(BASE_DIR, "scores", "ddr",        "ddr_axis_score.rds"))
imm_df  <- readRDS(file.path(BASE_DIR, "scores", "immune",     "immune_axis_score.rds"))
clin_df <- readRDS(file.path(BASE_DIR, "clinical",             "clinical_merged.rds"))

cat("  Epigenetic:", nrow(epi_df), "samples\n")
cat("  DDR:       ", nrow(ddr_df), "samples\n")
cat("  Immune:    ", nrow(imm_df), "samples\n")

## ── 3. MERGE AXIS SCORES ─────────────────────────────────────────────────────

cat("Merging axis scores on patient_id...\n")

# Select key columns from each axis
epi_sel <- epi_df %>%
  select(patient_id,
         Epigenetic_Score, Epi_Tertile,
         z_MHC_I, z_MHC_II, z_IFNg, z_ISG, z_HDAC, z_DNMT, z_closed, z_open)

ddr_sel <- ddr_df %>%
  select(patient_id,
         DDR_Axis_Score, DDR_Tertile,
         HR_Score, NHEJ_Score, AltEJ_Score, MMR_Score)

imm_sel <- imm_df %>%
  select(patient_id,
         Immune_Score, Immune_Phenotype, Immune_Tertile,
         Immune_Activation, Immune_Suppression, Stroma_Score,
         z_CYT, z_TIS, z_CD8, z_NK, z_Treg, z_Exhaust, z_M2, z_Stroma)

# Merge (inner join to keep only patients with all 3 scores)
merged_df <- epi_sel %>%
  inner_join(ddr_sel, by = "patient_id") %>%
  inner_join(imm_sel, by = "patient_id") %>%
  left_join(clin_df %>% select(patient_id, os_status, os_days, figo_stage,
                                age_dx, any_of(c("subtype","hpv_status_ish"))),
            by = "patient_id")

cat("  Complete-case samples (all 3 axes):", nrow(merged_df), "\n")

# Feature matrix for clustering: the 3 axis z-scores + sub-components
feature_cols <- c("Epigenetic_Score", "DDR_Axis_Score", "Immune_Score",
                  "z_MHC_I", "z_IFNg", "z_HDAC",
                  "HR_Score", "AltEJ_Score", "MMR_Score",
                  "z_CYT", "z_TIS", "z_Treg", "z_Exhaust", "Stroma_Score")

feature_mat <- merged_df %>%
  select(all_of(feature_cols)) %>%
  as.matrix()
rownames(feature_mat) <- merged_df$patient_id

# Scale features
feature_mat_scaled <- scale(feature_mat)
feature_mat_scaled[is.na(feature_mat_scaled)] <- 0  # impute NA with 0

cat("  Feature matrix:", nrow(feature_mat_scaled), "samples ×",
    ncol(feature_mat_scaled), "features\n")

## ── 4. ICA SCORE COMPUTATION ─────────────────────────────────────────────────

cat("\nComputing ICA Score (3 weighting methods)...\n")

# ── 4a. Method 1: Equal Weighting ────────────────────────────────────────────
merged_df <- merged_df %>%
  mutate(
    Epi_z  = scale(Epigenetic_Score)[,1],
    DDR_z  = scale(DDR_Axis_Score)[,1],
    Imm_z  = scale(Immune_Score)[,1],
    ICA_Score_Equal = (Epi_z + DDR_z + Imm_z) / 3
  )
cat("  Method 1 (equal weights) — ICA range:",
    round(range(merged_df$ICA_Score_Equal, na.rm=TRUE), 2), "\n")

# ── 4b. Method 2: PCA-weighted ────────────────────────────────────────────────
# Use first PC of the 3 axis scores — captures maximal shared variance
pca_result <- prcomp(
  merged_df %>% select(Epi_z, DDR_z, Imm_z) %>% na.omit(),
  scale. = FALSE
)
cat("  PCA variance explained (PC1):",
    round(100 * pca_result$sdev[1]^2 / sum(pca_result$sdev^2), 1), "%\n")

# Loadings of PC1
pc1_loadings <- pca_result$rotation[, 1]
cat("  PC1 loadings:", pc1_loadings, "\n")

# Project all samples onto PC1
ica_pca <- as.vector(
  scale(merged_df %>% select(Epi_z, DDR_z, Imm_z) %>% as.matrix()) %*%
    pca_result$rotation[, 1]
)
merged_df$ICA_Score_PCA <- ica_pca
saveRDS(pca_result, file.path(OUT_DIR, "pca_axis_result.rds"))

# ── 4c. Method 3: LASSO / Elastic Net weighting (supervised by OS) ───────────
# Fit Cox elastic net using the 3 axis z-scores as predictors → extract coefficients
# Requires survival outcome (OS)

tryCatch({
  surv_data <- merged_df %>%
    filter(!is.na(os_status), !is.na(os_days), os_days > 0) %>%
    select(Epi_z, DDR_z, Imm_z, os_status, os_days)

  if (nrow(surv_data) > 50) {
    library(glmnet)
    x_mat  <- as.matrix(surv_data[, c("Epi_z","DDR_z","Imm_z")])
    y_surv <- Surv(surv_data$os_days, surv_data$os_status)

    cv_cox <- cv.glmnet(
      x       = x_mat,
      y       = y_surv,
      family  = "cox",
      alpha   = 0.5,       # elastic net (0=ridge, 1=LASSO)
      nfolds  = 10,
      type.measure = "C"   # C-index
    )

    lasso_coef <- coef(cv_cox, s = "lambda.1se")
    cat("  Elastic-net weights (Cox-supervised):\n")
    print(lasso_coef)

    # Weighted ICA score
    weights <- as.numeric(lasso_coef)
    names(weights) <- rownames(lasso_coef)

    merged_df$ICA_Score_LASSO <-
      as.numeric(as.matrix(merged_df[, c("Epi_z","DDR_z","Imm_z")]) %*%
                   weights)

    saveRDS(cv_cox, file.path(OUT_DIR, "cox_lasso_model.rds"))
    fwrite(data.frame(Feature = names(weights), Weight = weights),
           file.path(OUT_DIR, "lasso_weights.csv"))
    cat("  ✓ LASSO weights computed\n")
  }
}, error = function(e) {
  message("LASSO weighting failed: ", e$message)
  merged_df$ICA_Score_LASSO <<- merged_df$ICA_Score_Equal  # fallback
})

# Use equal-weighted score as primary (update if LASSO gives better C-index in step 6)
merged_df$ICA_Score <- merged_df$ICA_Score_Equal

merged_df <- merged_df %>%
  mutate(
    ICA_Tertile = cut(ICA_Score,
                      breaks = quantile(ICA_Score, c(0,1/3,2/3,1), na.rm=TRUE),
                      labels = c("ICA_Low","ICA_Mid","ICA_High"),
                      include.lowest = TRUE),
    ICA_Binary = ifelse(ICA_Score >= median(ICA_Score, na.rm=TRUE),
                        "ICA_High", "ICA_Low")
  )

saveRDS(merged_df, file.path(OUT_DIR, "ica_score_all_samples.rds"))
fwrite(merged_df,  file.path(OUT_DIR, "ica_score_all_samples.csv"))
cat("✓ ICA scores saved\n")

## ── 5. CONSENSUS CLUSTERING (ConsensusClusterPlus) ───────────────────────────

cat("\nRunning Consensus Clustering (k = 2–6)...\n")

# ConsensusClusterPlus expects features × samples
ccp_input <- t(feature_mat_scaled)

set.seed(42)
cc_result <- tryCatch(
  ConsensusClusterPlus(
    d            = ccp_input,
    maxK         = 6,
    reps         = 1000,
    pItem        = 0.8,       # 80% sample subsampling
    pFeature     = 1.0,
    clusterAlg   = "hc",      # hierarchical clustering
    distance     = "pearson",
    seed         = 42,
    plot         = "pdf",
    title        = file.path(PLOT_DIR, "ConsensusCluster")
  ),
  error = function(e) {
    message("ConsensusClusterPlus error: ", e$message)
    NULL
  }
)

if (!is.null(cc_result)) {
  saveRDS(cc_result, file.path(OUT_DIR, "consensus_cluster_result.rds"))

  # Choose optimal k by PAC (Proportion of Ambiguous Clusterings)
  # Lower PAC = more stable clustering
  calc_pac <- function(cc_res, k, x1=0.1, x2=0.9) {
    cm  <- cc_res[[k]]$consensusMatrix
    Fn  <- ecdf(cm[lower.tri(cm)])
    PAC <- Fn(x2) - Fn(x1)
    return(PAC)
  }
  pac_vals <- sapply(2:6, function(k) calc_pac(cc_result, k))
  names(pac_vals) <- paste0("k=", 2:6)
  cat("  PAC values:\n")
  print(round(pac_vals, 4))

  optimal_k <- which.min(pac_vals) + 1  # +1 because PAC starts at k=2
  cat("  Optimal k:", optimal_k, "(lowest PAC)\n")

  # Extract cluster assignments for optimal k
  cluster_assign <- cc_result[[optimal_k]]$consensusClass
  merged_df$CC_Cluster <- as.character(cluster_assign[merged_df$patient_id])

  fwrite(data.frame(PAC = pac_vals, k = 2:6),
         file.path(OUT_DIR, "consensus_pac_values.csv"))
  cat("✓ Consensus clustering done (optimal k =", optimal_k, ")\n")
}

## ── 6. NMF CLUSTERING ────────────────────────────────────────────────────────

cat("\nRunning NMF (rank = 2–5)...\n")

# NMF requires non-negative matrix; shift if needed
nmf_input <- feature_mat_scaled - min(feature_mat_scaled, na.rm=TRUE) + 0.001
nmf_input[nmf_input < 0] <- 0
nmf_input <- t(nmf_input)  # features × samples for NMF

set.seed(42)
nmf_result <- tryCatch(
  nmf(nmf_input, rank = 2:5, nrun = 50, method = "brunet",
      .options = "p4"),  # parallel, 4 cores
  error = function(e) {
    message("NMF parallel failed: ", e$message, "\nRetrying single-core...")
    nmf(nmf_input, rank = 2:5, nrun = 30, method = "brunet")
  }
)

if (!is.null(nmf_result)) {
  saveRDS(nmf_result, file.path(OUT_DIR, "nmf_result.rds"))

  # Plot NMF consensus and silhouette
  tryCatch({
    pdf(file.path(PLOT_DIR, "NMF_rank_survey.pdf"), width = 12, height = 8)
    plot(nmf_result)
    dev.off()
    cat("✓ NMF rank survey plot saved\n")
  }, error = function(e) message("NMF plot failed: ", e$message))

  # Extract k=3 NMF cluster assignments (commonly optimal for CESC)
  best_nmf <- nmf_result$fit[["3"]]  # adjust if different rank wins
  nmf_clusters <- predict(best_nmf, what = "samples")
  merged_df$NMF_Cluster <- as.character(nmf_clusters)
  cat("✓ NMF clustering done\n")
}

## ── 7. HIERARCHICAL CLUSTERING ───────────────────────────────────────────────

cat("\nRunning hierarchical clustering...\n")

dist_mat  <- dist(feature_mat_scaled, method = "euclidean")
hc_result <- hclust(dist_mat, method = "ward.D2")
saveRDS(hc_result, file.path(OUT_DIR, "hclust_result.rds"))

# Cut at k=3 for initial annotation
merged_df$HC_Cluster <- as.character(cutree(hc_result, k = 3))
cat("✓ Hierarchical clustering done\n")

## ── 8. ICA STATE ANNOTATION ──────────────────────────────────────────────────
## Interpret clusters biologically based on mean axis scores per cluster

cat("\nAnnotating ICA tumor states...\n")

cluster_profiles <- merged_df %>%
  group_by(HC_Cluster) %>%
  summarise(
    n            = n(),
    mean_Epi     = mean(Epigenetic_Score, na.rm=TRUE),
    mean_DDR     = mean(DDR_Axis_Score,   na.rm=TRUE),
    mean_Immune  = mean(Immune_Score,     na.rm=TRUE),
    mean_ICA     = mean(ICA_Score,        na.rm=TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_ICA))

cat("  Cluster profiles:\n")
print(cluster_profiles)

# Automated state labeling heuristic:
#   ICA-State-I:   High Immune + High Epigenetic → "Immune Hot / Epigenetically Open"
#   ICA-State-II:  Mixed                          → "Intermediate"
#   ICA-State-III: Low Immune + High HDAC         → "Immune Cold / Epigenetically Silenced"
#   ICA-State-IV:  High DDR (error-prone)         → "DDR-deficient / Hypermutated"
assign_state <- function(epi, ddr, imm) {
  case_when(
    imm >= 0.5  & epi >= 0.5                     ~ "ICA-I: Hot/Open",
    ddr >= 0.5  & imm < 0                        ~ "ICA-II: DDR-deficient",
    imm < -0.5  & epi < -0.5                     ~ "ICA-III: Cold/Silenced",
    TRUE                                           ~ "ICA-IV: Intermediate"
  )
}

merged_df <- merged_df %>%
  mutate(
    ICA_State = assign_state(
      scale(Epigenetic_Score)[,1],
      scale(DDR_Axis_Score)[,1],
      scale(Immune_Score)[,1]
    ),
    ICA_State = factor(ICA_State,
                       levels = c("ICA-I: Hot/Open", "ICA-II: DDR-deficient",
                                  "ICA-III: Cold/Silenced", "ICA-IV: Intermediate"))
  )

cat("  ICA State distribution:\n")
print(table(merged_df$ICA_State))

# Save final merged + clustered data
saveRDS(merged_df, file.path(OUT_DIR, "ica_clusters.rds"))
fwrite(merged_df,  file.path(OUT_DIR, "ica_clusters.csv"))
fwrite(cluster_profiles, file.path(OUT_DIR, "cluster_profiles.csv"))

## ── 9. PLOTS ─────────────────────────────────────────────────────────────────

# 9a. Three-axis score scatter (Epigenetic vs Immune, colored by DDR)
tryCatch({
  p_tri <- ggplot(merged_df, aes(x = Epigenetic_Score, y = Immune_Score,
                                  color = DDR_Axis_Score,
                                  shape = ICA_State)) +
    geom_point(alpha = 0.8, size = 2) +
    scale_color_gradient2(low="#1A9641", mid="#FFF2AE", high="#D7191C",
                          midpoint=0, name="DDR\nAxis") +
    scale_shape_manual(values = c(16, 17, 15, 18)) +
    theme_bw(base_size = 12) +
    labs(title = "ICA Three-Axis Space — TCGA-CESC",
         x = "Epigenetic Axis Score", y = "Immune Axis Score",
         shape = "ICA State")

  ggsave(file.path(PLOT_DIR, "ICA_three_axis_scatter.pdf"),
         p_tri, width = 9, height = 7)
}, error = function(e) message("Scatter failed: ", e$message))

# 9b. ICA Score boxplot by state
tryCatch({
  p_box <- ggplot(merged_df, aes(x = ICA_State, y = ICA_Score, fill = ICA_State)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.8) +
    geom_jitter(width = 0.2, size = 0.8, alpha = 0.4) +
    scale_fill_manual(values = c("ICA-I: Hot/Open"      = "#D73027",
                                 "ICA-II: DDR-deficient" = "#FC8D59",
                                 "ICA-III: Cold/Silenced"= "#4575B4",
                                 "ICA-IV: Intermediate"  = "#91BFDB")) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle=25, hjust=1), legend.position="none") +
    labs(title = "ICA Score by Tumor State", x = NULL, y = "ICA Score")

  ggsave(file.path(PLOT_DIR, "ICA_score_by_state_boxplot.pdf"),
         p_box, width = 7, height = 6)
}, error = function(e) message("Boxplot failed: ", e$message))

# 9c. Heatmap: all 3 axis scores + sub-components, ordered by ICA Score
tryCatch({
  heatmap_cols <- c("Epigenetic_Score", "DDR_Axis_Score", "Immune_Score",
                    "z_MHC_I", "z_IFNg", "z_HDAC", "z_DNMT",
                    "HR_Score", "AltEJ_Score",
                    "z_CYT", "z_TIS", "z_Treg", "Stroma_Score")
  heatmap_cols_avail <- intersect(heatmap_cols, colnames(merged_df))

  hm_mat <- t(scale(as.matrix(merged_df[, heatmap_cols_avail])))
  colnames(hm_mat) <- merged_df$patient_id

  col_ord <- order(merged_df$ICA_Score, na.last=TRUE)
  ann_col_df <- data.frame(
    ICA_State = merged_df$ICA_State[col_ord],
    row.names = merged_df$patient_id[col_ord]
  )

  pdf(file.path(PLOT_DIR, "ICA_feature_heatmap.pdf"), width = 18, height = 7)
  pheatmap(hm_mat[, col_ord],
           annotation_col  = ann_col_df,
           cluster_cols    = FALSE,
           cluster_rows    = TRUE,
           show_colnames   = FALSE,
           color  = colorRampPalette(c("#4575B4","white","#D73027"))(100),
           breaks = seq(-3,3,length.out=101),
           main   = "ICA Feature Scores — Ordered by ICA Score",
           border_color = NA,
           fontsize_row = 9,
           annotation_colors = list(
             ICA_State = c("ICA-I: Hot/Open"       = "#D73027",
                           "ICA-II: DDR-deficient"  = "#FC8D59",
                           "ICA-III: Cold/Silenced" = "#4575B4",
                           "ICA-IV: Intermediate"   = "#91BFDB")
           ))
  dev.off()
  cat("✓ ICA feature heatmap saved\n")
}, error = function(e) message("Heatmap failed: ", e$message))

# 9d. UMAP dimensionality reduction
tryCatch({
  if (requireNamespace("umap", quietly = TRUE)) {
    library(umap)
    set.seed(42)
    umap_res <- umap(feature_mat_scaled)
    umap_df  <- data.frame(
      UMAP1      = umap_res$layout[,1],
      UMAP2      = umap_res$layout[,2],
      patient_id = rownames(feature_mat_scaled)
    ) %>% left_join(merged_df %>% select(patient_id, ICA_State, ICA_Score), by="patient_id")

    p_umap <- ggplot(umap_df, aes(x=UMAP1, y=UMAP2, color=ICA_State)) +
      geom_point(size=1.5, alpha=0.8) +
      scale_color_manual(values = c("ICA-I: Hot/Open"      = "#D73027",
                                    "ICA-II: DDR-deficient" = "#FC8D59",
                                    "ICA-III: Cold/Silenced"= "#4575B4",
                                    "ICA-IV: Intermediate"  = "#91BFDB")) +
      theme_bw(base_size=12) +
      labs(title="UMAP of ICA Feature Space", color="ICA State")

    ggsave(file.path(PLOT_DIR, "ICA_umap.pdf"), p_umap, width=8, height=6)
    cat("✓ UMAP saved\n")
  }
}, error = function(e) message("UMAP failed: ", e$message))

## ── 10. SUMMARY ──────────────────────────────────────────────────────────────

cat("\n========== ICA SCORING SUMMARY ==========\n")
cat("Complete-case samples:", nrow(merged_df), "\n")
cat("\nICA Score (equal weights):\n")
print(summary(merged_df$ICA_Score))
cat("\nICA Tertile distribution:\n")
print(table(merged_df$ICA_Tertile))
cat("\nICA State distribution:\n")
print(table(merged_df$ICA_State))

cat("\n✓ Step 5 complete. Outputs in:", normalizePath(OUT_DIR), "\n")
cat("  Next: Run 06_SurvivalAnalysis.R\n\n")

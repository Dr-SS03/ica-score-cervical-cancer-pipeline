## =============================================================================
## ICA Score Pipeline — Step 4: Immune Axis Scoring
## Script: 04_ImmuneScoring.R
##
## Computes:
##   A. ssGSEA: CYT score, IFN-γ GEP (Ayers 2017), T-cell inflamed GEP,
##              exhaustion, Treg, NK, macrophage polarization signatures
##   B. CIBERSORT-style deconvolution (immunedeconv R package — no license needed)
##   C. xCell cell type enrichment (alternative to CIBERSORT)
##   D. Key single-gene markers: PD-L1, PD-1, CTLA4, LAG3, TIM3
##   E. Composite Immune Axis Score
##
## Note on CIBERSORT:
##   The original CIBERSORT requires a Stanford license (cibersort.stanford.edu).
##   This script uses `immunedeconv` which wraps CIBERSORT, xCell, TIMER,
##   EPIC, QUANTISEQ, and MCP-counter — no license needed for xCell/TIMER/EPIC.
##   To use CIBERSORT proper, place CIBERSORT.R + LM22.txt in data/ and
##   uncomment the CIBERSORT section below.
##
## Inputs:
##   data/TCGA_CESC/rna/rna_se.rds
##   data/TCGA_CESC/rna/fpkm_matrix.rds
##
## Outputs → data/TCGA_CESC/scores/immune/
##   immune_gsva_scores.rds / .csv
##   immune_deconv_xcell.rds / .csv
##   immune_deconv_epic.rds  / .csv
##   immune_axis_score.rds   / .csv
## =============================================================================

## ── 0. PACKAGES ──────────────────────────────────────────────────────────────

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

pkgs_bioc <- c("GSVA", "GSEABase", "SummarizedExperiment", "limma")
pkgs_cran <- c("tidyverse", "data.table", "pheatmap", "ggpubr", "RColorBrewer")

for (p in pkgs_bioc) if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p, ask=FALSE)
for (p in pkgs_cran) if (!requireNamespace(p, quietly=TRUE)) install.packages(p)

# immunedeconv — immune deconvolution meta-package
if (!requireNamespace("immunedeconv", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  remotes::install_github("omnideconv/immunedeconv")
}

suppressPackageStartupMessages({
  library(GSVA)
  library(GSEABase)
  library(SummarizedExperiment)
  library(limma)
  library(tidyverse)
  library(data.table)
  library(pheatmap)
  library(ggpubr)
})

## ── 1. PATHS ─────────────────────────────────────────────────────────────────

BASE_DIR <- file.path("data", "TCGA_CESC")
OUT_DIR  <- file.path(BASE_DIR, "scores", "immune")
PLOT_DIR <- file.path(OUT_DIR, "plots")
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

## ── 2. LOAD DATA ─────────────────────────────────────────────────────────────

cat("Loading RNA-seq data...\n")
rna_se   <- readRDS(file.path(BASE_DIR, "rna", "rna_se.rds"))
fpkm_mat <- readRDS(file.path(BASE_DIR, "rna", "fpkm_matrix.rds"))

# Convert to symbol-indexed log2FPKM
log2fpkm <- log2(fpkm_mat + 1)
gene_map  <- as.data.frame(rowData(rna_se)) %>%
  rownames_to_column("gene_id") %>%
  select(gene_id, gene_name) %>%
  filter(!is.na(gene_name), gene_name != "")

log2fpkm_sym <- log2fpkm[rownames(log2fpkm) %in% gene_map$gene_id, ]
rownames(log2fpkm_sym) <- gene_map$gene_name[match(rownames(log2fpkm_sym), gene_map$gene_id)]
log2fpkm_sym <- limma::avereps(log2fpkm_sym, ID = rownames(log2fpkm_sym))

# EPIC / xCell need TPM (untransformed FPKM ≈ TPM for deconvolution purposes)
fpkm_sym <- fpkm_mat[rownames(fpkm_mat) %in% gene_map$gene_id, ]
rownames(fpkm_sym) <- gene_map$gene_name[match(rownames(fpkm_sym), gene_map$gene_id)]
fpkm_sym <- limma::avereps(fpkm_sym, ID = rownames(fpkm_sym))

cat("  Expression matrix:", nrow(log2fpkm_sym), "genes ×", ncol(log2fpkm_sym), "samples\n")

## ── 3. IMMUNE GENE SETS ──────────────────────────────────────────────────────

immune_gene_sets <- list(

  # Cytolytic Activity Score (CYT)
  # Ref: Rooney et al., Cell 2015
  CYT_Score = c("PRF1", "GZMA"),

  # Expanded CYT
  CYT_Expanded = c("PRF1", "GZMA", "GZMB", "GZMH", "GZMK", "GNLY"),

  # IFN-γ 18-gene GEP (T-cell inflamed GEP / TIS)
  # Ref: Ayers et al., JCI 2017; Cristescu et al., Science 2018
  TIS_Score = c(
    "PDCD1LG2", "CD274",                             # PD-L1, PD-L2
    "LAG3", "TIGIT",
    "CD8A", "CD8B",
    "GZMA", "GZMB", "PRF1",
    "CXCL9", "CXCL10", "CXCL11",
    "IDO1",
    "HLA-DQA1", "HLA-DRB1",
    "STAT1", "JAK2",
    "CMKLR1"
  ),

  # CD8+ T cell signature
  # Ref: Bindea et al., Immunity 2013
  CD8_Tcell = c(
    "CD8A", "CD8B",
    "GZMA", "GZMB", "GZMK", "GZMH",
    "PRF1", "GNLY",
    "IFNG",
    "TBX21",                                          # T-bet
    "EOMES",
    "CXCR3", "CXCR6"
  ),

  # T cell exhaustion signature
  # Ref: Wherry & Kurachi, Nat Rev Immunol 2015
  T_Exhaustion = c(
    "PDCD1",                                          # PD-1
    "LAG3", "TIGIT", "HAVCR2",                       # TIM-3
    "CTLA4", "BTLA",
    "TOX", "NR4A1",                                   # Exhaustion TFs
    "ENTPD1",                                         # CD39
    "EOMES",
    "VCAM1"
  ),

  # Regulatory T cell (Treg) signature
  # Ref: Bindea et al., Immunity 2013
  Treg = c(
    "FOXP3", "IL2RA",                                 # CD25
    "CTLA4", "TNFRSF18",                             # GITR
    "IKZF2",                                          # Helios
    "ENTPD1",                                         # CD39
    "NT5E",                                           # CD73
    "IL10", "TGFB1",
    "TNFRSF4"                                         # OX40
  ),

  # NK cell signature
  NK_Cell = c(
    "NCAM1",                                          # CD56
    "FCGR3A",                                         # CD16
    "KLRB1", "KLRD1", "KLRK1",
    "NCR1", "NCR2", "NCR3",
    "GNLY", "PRF1", "GZMB",
    "KIR2DL1", "KIR2DL3", "KIR3DL1"
  ),

  # M1 macrophage (pro-inflammatory)
  M1_Macrophage = c(
    "CD68", "CD80",
    "IL1B", "IL6", "TNF",
    "NOS2",                                           # iNOS
    "CD86",
    "IL12A", "IL12B",
    "CXCL10", "CXCL9"
  ),

  # M2 macrophage (immunosuppressive)
  M2_Macrophage = c(
    "CD163", "MRC1",                                  # CD206
    "IL10", "TGFB1",
    "ARG1",                                           # Arginase
    "IL4R",
    "CCL17", "CCL22",
    "VEGFA"
  ),

  # Immune exclusion / stroma
  Stroma_Exclusion = c(
    "FAP", "ACTA2",                                   # CAF markers
    "COL1A1", "COL1A2", "FN1",
    "TGFB1", "TGFB2", "TGFB3",
    "CTGF",
    "PDGFRA", "PDGFRB",
    "THY1"                                            # CD90
  ),

  # Immune checkpoint molecules
  Checkpoints = c(
    "CD274",                                          # PD-L1
    "PDCD1LG2",                                       # PD-L2
    "PDCD1",                                          # PD-1
    "CTLA4",
    "LAG3",
    "HAVCR2",                                         # TIM-3
    "TIGIT",
    "BTLA",
    "ADORA2A",
    "IDO1", "IDO2",
    "CD47", "SIRPA"
  ),

  # B cell / tertiary lymphoid structures (TLS)
  TLS_Signature = c(
    "CD19", "MS4A1",                                  # CD20
    "CD79A", "CD79B",
    "CXCL13",
    "LAMP3",
    "CCL19", "CCL21",
    "CXCR4", "CXCR5",
    "BCL6"
  )
)

cat("Immune gene sets defined:\n")
for (nm in names(immune_gene_sets)) {
  n <- sum(immune_gene_sets[[nm]] %in% rownames(log2fpkm_sym))
  cat(sprintf("  %-22s %2d / %2d found\n", nm, n, length(immune_gene_sets[[nm]])))
}

## ── 4. ssGSEA SCORING ────────────────────────────────────────────────────────

cat("\nRunning ssGSEA for immune signatures...\n")

gsc_immune <- GeneSetCollection(
  mapply(function(genes, nm) GeneSet(genes, setName = nm),
         immune_gene_sets, names(immune_gene_sets))
)

gsva_param <- ssgseaParam(
  exprData  = log2fpkm_sym,
  geneSets  = gsc_immune,
  normalize = TRUE
)

immune_scores <- tryCatch(
  gsva(gsva_param, verbose = TRUE),
  error = function(e) {
    message("ssGSEA failed: ", e$message)
    gsva(gsvaParam(log2fpkm_sym, gsc_immune), verbose = TRUE)
  }
)

immune_df <- as.data.frame(t(immune_scores)) %>%
  rownames_to_column("sample_id") %>%
  mutate(patient_id = substr(sample_id, 1, 12))

saveRDS(immune_scores, file.path(OUT_DIR, "immune_gsva_scores.rds"))
fwrite(immune_df,      file.path(OUT_DIR, "immune_gsva_scores.csv"))
cat("✓ ssGSEA immune scores saved\n")

## ── 5. SINGLE-GENE IMMUNE BIOMARKERS ─────────────────────────────────────────

cat("\nExtracting single-gene immune biomarkers...\n")

single_genes <- c("CD274", "PDCD1", "CTLA4", "LAG3", "HAVCR2",
                  "TIGIT", "IDO1", "CD8A", "FOXP3", "CD4",
                  "PRF1", "GZMA", "GZMB", "IFNG", "STAT1",
                  "CXCL9", "CXCL10", "IL6", "TNF", "IL10")

available_genes <- intersect(single_genes, rownames(log2fpkm_sym))
single_gene_df  <- as.data.frame(t(log2fpkm_sym[available_genes, ])) %>%
  rownames_to_column("sample_id") %>%
  mutate(patient_id = substr(sample_id, 1, 12))

fwrite(single_gene_df, file.path(OUT_DIR, "single_gene_immune_markers.csv"))
cat("✓ Single-gene markers extracted (", length(available_genes), "genes)\n")

## ── 6. IMMUNE DECONVOLUTION (immunedeconv / EPIC / xCell) ────────────────────

cat("\nRunning immune cell deconvolution...\n")

# 6a. EPIC (Tumor Infiltrating Cell Estimation)
# Ref: Racle et al., eLife 2017 — no license, works on bulk RNA
tryCatch({
  if (requireNamespace("immunedeconv", quietly = TRUE)) {
    library(immunedeconv)

    cat("  Running EPIC...\n")
    epic_res <- deconvolute(fpkm_sym, method = "epic")
    epic_df  <- as.data.frame(t(epic_res)) %>%
      rownames_to_column("sample_id") %>%
      mutate(patient_id = substr(sample_id, 1, 12))
    colnames(epic_df)[2:(ncol(epic_res)+1)] <- epic_res$cell_type

    saveRDS(epic_df, file.path(OUT_DIR, "immune_deconv_epic.rds"))
    fwrite(epic_df,  file.path(OUT_DIR, "immune_deconv_epic.csv"))
    cat("  ✓ EPIC deconvolution done\n")

    # 6b. xCell — 64 cell type signatures, gene expression based
    cat("  Running xCell...\n")
    xcell_res <- deconvolute(fpkm_sym, method = "xcell")
    xcell_df  <- as.data.frame(t(xcell_res)) %>%
      rownames_to_column("sample_id") %>%
      mutate(patient_id = substr(sample_id, 1, 12))
    colnames(xcell_df)[2:(ncol(xcell_res)+1)] <- xcell_res$cell_type

    saveRDS(xcell_df, file.path(OUT_DIR, "immune_deconv_xcell.rds"))
    fwrite(xcell_df,  file.path(OUT_DIR, "immune_deconv_xcell.csv"))
    cat("  ✓ xCell deconvolution done\n")

    # 6c. MCP-counter (marker gene-based, robust for FFPE data)
    cat("  Running MCP-counter...\n")
    mcp_res <- deconvolute(fpkm_sym, method = "mcp_counter")
    mcp_df  <- as.data.frame(t(mcp_res)) %>%
      rownames_to_column("sample_id") %>%
      mutate(patient_id = substr(sample_id, 1, 12))
    colnames(mcp_df)[2:(ncol(mcp_res)+1)] <- mcp_res$cell_type

    saveRDS(mcp_df, file.path(OUT_DIR, "immune_deconv_mcp.rds"))
    fwrite(mcp_df,  file.path(OUT_DIR, "immune_deconv_mcp.csv"))
    cat("  ✓ MCP-counter deconvolution done\n")

  } else {
    message("immunedeconv not available — skipping deconvolution")
    message("Install with: remotes::install_github('omnideconv/immunedeconv')")
  }

}, error = function(e) {
  message("Deconvolution failed: ", e$message)
})

## ── OPTIONAL: CIBERSORT (requires license) ─────────────────────────────────
## Uncomment if you have CIBERSORT.R and LM22.txt from Stanford
# tryCatch({
#   source("data/CIBERSORT.R")  # from cibersort.stanford.edu
#   lm22_path  <- "data/LM22.txt"
#   cib_input  <- fpkm_sym
#
#   # CIBERSORT requires raw FPKM matrix, no log transform
#   cib_res <- CIBERSORT(sig_matrix = lm22_path,
#                         mixture_file = cib_input,
#                         perm = 100, QN = TRUE, absolute = FALSE)
#   fwrite(as.data.frame(cib_res) %>% rownames_to_column("sample_id"),
#          file.path(OUT_DIR, "cibersort_results.csv"))
#   cat("✓ CIBERSORT complete\n")
# }, error = function(e) message("CIBERSORT: ", e$message))

## ── 7. COMPOSITE IMMUNE AXIS SCORE ───────────────────────────────────────────

cat("\nComputing composite Immune Axis Score...\n")

immune_axis_df <- immune_df %>%
  mutate(
    # Z-scale components
    z_CYT      = scale(CYT_Score)[,1],
    z_TIS      = scale(TIS_Score)[,1],
    z_CD8      = scale(CD8_Tcell)[,1],
    z_NK       = scale(NK_Cell)[,1],
    z_Treg     = scale(Treg)[,1],
    z_Exhaust  = scale(T_Exhaustion)[,1],
    z_M2       = scale(M2_Macrophage)[,1],
    z_Stroma   = scale(Stroma_Exclusion)[,1],

    # Composite:
    # (+) cytolytic + TIS + CD8 + NK → active immune
    # (−) Treg + exhaustion + M2 + stroma → suppressive
    Immune_Score =
      (z_CYT + z_TIS + z_CD8 + z_NK) / 4 -
      (z_Treg + z_Exhaust + z_M2 + z_Stroma) / 4,

    # Sub-scores
    Immune_Activation   = (z_CYT + z_TIS + z_CD8 + z_NK) / 4,
    Immune_Suppression  = (z_Treg + z_Exhaust + z_M2) / 3,
    Stroma_Score        = z_Stroma,

    # Immune phenotype classification (Tumeh et al., Nature 2014)
    Immune_Phenotype = case_when(
      Immune_Score >= quantile(Immune_Score, 0.67, na.rm=TRUE)  ~ "Inflamed",
      Immune_Score <= quantile(Immune_Score, 0.33, na.rm=TRUE)  ~ "Desert",
      TRUE                                                        ~ "Excluded"
    ),
    Immune_Phenotype = factor(Immune_Phenotype,
                               levels = c("Desert", "Excluded", "Inflamed")),

    Immune_Tertile = cut(Immune_Score,
                         breaks = quantile(Immune_Score, c(0,1/3,2/3,1), na.rm=TRUE),
                         labels = c("Immune_Low", "Immune_Mid", "Immune_High"),
                         include.lowest = TRUE)
  )

saveRDS(immune_axis_df, file.path(OUT_DIR, "immune_axis_score.rds"))
fwrite(immune_axis_df,  file.path(OUT_DIR, "immune_axis_score.csv"))
cat("✓ Immune Axis Score saved\n")

## ── 8. PLOTS ─────────────────────────────────────────────────────────────────

# Immune score distribution
tryCatch({
  p_imm <- ggplot(immune_axis_df, aes(x = Immune_Score, fill = Immune_Phenotype)) +
    geom_histogram(bins = 40, color = "white", linewidth = 0.2) +
    scale_fill_manual(values = c("Desert"   = "#4575B4",
                                 "Excluded" = "#FEE090",
                                 "Inflamed" = "#D73027")) +
    theme_bw(base_size = 12) +
    labs(title = "Immune Axis Score — TCGA-CESC",
         x = "Immune Axis Score", y = "Count",
         fill = "Immune\nPhenotype")

  ggsave(file.path(PLOT_DIR, "immune_axis_distribution.pdf"),
         p_imm, width = 8, height = 5)
}, error = function(e) message("Plot failed: ", e$message))

# Component heatmap
tryCatch({
  comp_cols <- c("CYT_Score", "TIS_Score", "CD8_Tcell", "NK_Cell",
                 "Treg", "T_Exhaustion", "M1_Macrophage", "M2_Macrophage",
                 "Stroma_Exclusion", "Checkpoints")
  mat_comp  <- t(scale(as.matrix(immune_df[, comp_cols])))

  # Order samples by Immune_Score
  col_order <- order(immune_axis_df$Immune_Score)
  ann_col   <- data.frame(
    Phenotype = immune_axis_df$Immune_Phenotype[col_order],
    row.names = immune_df$sample_id[col_order]
  )

  pdf(file.path(PLOT_DIR, "immune_component_heatmap.pdf"), width = 16, height = 5)
  pheatmap(mat_comp[, col_order],
           annotation_col  = ann_col,
           cluster_cols    = FALSE,
           cluster_rows    = TRUE,
           show_colnames   = FALSE,
           color           = colorRampPalette(c("#4575B4","white","#D73027"))(100),
           breaks          = seq(-3, 3, length.out = 101),
           main            = "Immune Component Scores — Ordered by Immune Axis Score",
           fontsize_row    = 9,
           border_color    = NA,
           annotation_colors = list(
             Phenotype = c(Desert="steelblue", Excluded="gold", Inflamed="firebrick")
           ))
  dev.off()
  cat("✓ Component heatmap saved\n")
}, error = function(e) message("Heatmap failed: ", e$message))

# CD8 vs Treg scatter
tryCatch({
  p_scat <- ggplot(immune_axis_df, aes(x = z_CD8, y = z_Treg,
                                        color = Immune_Phenotype)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = c("Desert"="steelblue","Excluded"="gold","Inflamed"="firebrick")) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    theme_bw(base_size = 12) +
    labs(title = "CD8+ T cell vs. Treg Balance",
         x = "CD8 T cell Score (z)", y = "Treg Score (z)")

  ggsave(file.path(PLOT_DIR, "CD8_vs_Treg_scatter.pdf"),
         p_scat, width = 7, height = 6)
}, error = function(e) message("Scatter failed: ", e$message))

## ── 9. SUMMARY ───────────────────────────────────────────────────────────────

cat("\n========== IMMUNE SCORING SUMMARY ==========\n")
cat("Samples scored:", nrow(immune_axis_df), "\n")
cat("\nImmune Phenotype Distribution:\n")
print(table(immune_axis_df$Immune_Phenotype))
cat("\nImmune Score — summary:\n")
print(summary(immune_axis_df$Immune_Score))

cat("\n✓ Step 4 complete. Outputs in:", normalizePath(OUT_DIR), "\n")
cat("  Next: Run 05_ICAScore_Clustering.R\n\n")

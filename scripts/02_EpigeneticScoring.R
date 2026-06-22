## =============================================================================
## ICA Score Pipeline — Step 2: Epigenetic Axis Scoring
## Script: 02_EpigeneticScoring.R
##
## Computes:
##   A. ssGSEA/GSVA scores for HDAC activity, DNMT activity,
##      MHC-I/II antigen presentation machinery, ISG signatures
##   B. DNA methylation β-value analysis at immune gene promoters
##      (MHC-I, CIITA, JAK1, B2M, TAP1/2) — hypermethylation = silencing
##
## Inputs (from 01_TCGA_CESC_DataDownload.R):
##   data/TCGA_CESC/rna/rna_se.rds
##   data/TCGA_CESC/rna/fpkm_matrix.rds
##   data/TCGA_CESC/methylation/methylation_se.rds
##   data/TCGA_CESC/methylation/probe_annotation.csv
##
## Outputs → data/TCGA_CESC/scores/epigenetic/
##   epigenetic_gsva_scores.rds / .csv
##   mhc_methylation_scores.rds / .csv
##   epigenetic_axis_score.rds  / .csv  ← final per-sample score
## =============================================================================

## ── 0. PACKAGES ──────────────────────────────────────────────────────────────

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

pkgs_bioc <- c("GSVA", "GSEABase", "SummarizedExperiment",
               "limma", "minfi", "IlluminaHumanMethylation450kanno.ilmn12.hg19")
pkgs_cran <- c("tidyverse", "data.table", "pheatmap", "RColorBrewer", "ggpubr")

for (p in pkgs_bioc) if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p, ask=FALSE)
for (p in pkgs_cran) if (!requireNamespace(p, quietly=TRUE)) install.packages(p)

suppressPackageStartupMessages({
  library(GSVA)
  library(GSEABase)
  library(SummarizedExperiment)
  library(limma)
  library(minfi)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  library(tidyverse)
  library(data.table)
  library(pheatmap)
  library(RColorBrewer)
  library(ggpubr)
})

## ── 1. PATHS & DIRECTORIES ───────────────────────────────────────────────────

BASE_DIR  <- file.path("data", "TCGA_CESC")
OUT_DIR   <- file.path(BASE_DIR, "scores", "epigenetic")
PLOT_DIR  <- file.path(OUT_DIR, "plots")
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

## ── 2. LOAD DATA ─────────────────────────────────────────────────────────────

cat("Loading RNA-seq data...\n")
rna_se      <- readRDS(file.path(BASE_DIR, "rna", "rna_se.rds"))
fpkm_mat    <- readRDS(file.path(BASE_DIR, "rna", "fpkm_matrix.rds"))

# Use log2(FPKM+1) for GSVA — better distributional properties than raw FPKM
log2fpkm    <- log2(fpkm_mat + 1)

# Replace Ensembl IDs with gene symbols using rowData
gene_map <- as.data.frame(rowData(rna_se)) %>%
  rownames_to_column("gene_id") %>%
  select(gene_id, gene_name) %>%
  filter(!is.na(gene_name), gene_name != "")

# Average duplicated gene symbols
log2fpkm_sym <- log2fpkm[rownames(log2fpkm) %in% gene_map$gene_id, ]
rownames(log2fpkm_sym) <- gene_map$gene_name[match(rownames(log2fpkm_sym), gene_map$gene_id)]
# Collapse duplicates by mean
log2fpkm_sym <- limma::avereps(log2fpkm_sym, ID = rownames(log2fpkm_sym))
cat("  Expression matrix:", nrow(log2fpkm_sym), "genes ×", ncol(log2fpkm_sym), "samples\n")

## ── 3. DEFINE GENE SETS ──────────────────────────────────────────────────────
## All gene sets based on published curated lists; references noted inline.

gene_sets <- list(

  # -- Epigenetic repressors --------------------------------------------------
  # HDAC activity: class I/II HDAC complex subunits + PRC2 complex
  # Ref: Greer & Shi, Nat Rev Mol Cell Biol 2012
  HDAC_Activity = c(
    "HDAC1", "HDAC2", "HDAC3", "HDAC8",          # Class I
    "HDAC4", "HDAC5", "HDAC6", "HDAC7", "HDAC9",  # Class IIa
    "HDAC10", "HDAC11",                             # Class IIb, IV
    "EZH2", "EED", "SUZ12", "RBBP4", "RBBP7",     # PRC2 complex
    "BMI1", "RING1", "RNF2",                        # PRC1 complex
    "DNMT3A", "DNMT3B", "DNMT1", "DNMT3L"          # DNA methyltransferases
  ),

  # DNMT activity signature
  # Ref: Schubeler, Nature 2015
  DNMT_Activity = c(
    "DNMT1", "DNMT3A", "DNMT3B", "DNMT3L",
    "UHRF1", "PCNA", "HELLS", "LSH",
    "TET1", "TET2", "TET3"                         # TET demethylases (inverse)
  ),

  # -- Antigen presentation machinery (APM) -----------------------------------
  # MHC class I: core APM genes
  # Ref: Rosenthal et al., Science 2019; Shukla et al., Science 2019
  MHC_I_APM = c(
    "HLA-A", "HLA-B", "HLA-C",                    # MHC-I heavy chains
    "B2M",                                          # Beta-2 microglobulin
    "TAP1", "TAP2",                                 # Peptide transporters
    "TAPBP",                                        # Tapasin
    "CALR", "CANX", "PDIA3",                       # ER chaperones
    "ERAP1", "ERAP2",                               # Peptide trimming
    "NLRC5"                                         # MHC-I transactivator
  ),

  # MHC class II
  MHC_II_APM = c(
    "HLA-DRA", "HLA-DRB1", "HLA-DRB3",
    "HLA-DQA1", "HLA-DQB1",
    "HLA-DPA1", "HLA-DPB1",
    "CIITA",                                        # MHC-II master regulator
    "CD74"                                          # Invariant chain
  ),

  # -- Interferon response ----------------------------------------------------
  # ISG signature: type I IFN-stimulated genes
  # Ref: Liberzon et al., MSigDB HALLMARK_INTERFERON_ALPHA_RESPONSE
  ISG_TypeI = c(
    "IFIT1", "IFIT2", "IFIT3", "IFIT5",
    "IFI6", "IFI27", "IFI35", "IFI44", "IFI44L",
    "IFITM1", "IFITM2", "IFITM3",
    "ISG15", "ISG20",
    "MX1", "MX2",
    "OAS1", "OAS2", "OAS3", "OASL",
    "RSAD2", "HERC5", "HERC6",
    "DDX58", "IFIH1",                               # RIG-I, MDA5
    "IRF7", "IRF9",
    "STAT1", "STAT2"
  ),

  # IFN-γ response signature
  # Ref: Ayers et al., JCI 2017 (18-gene T-cell inflamed GEP)
  IFNg_Response = c(
    "PDCD1LG2", "CD274",                            # PD-L1, PD-L2
    "LAG3", "TIGIT",
    "CD8A", "CD8B",
    "GZMA", "GZMB", "PRF1",
    "CXCL9", "CXCL10", "CXCL11",
    "IDO1",
    "HLA-DQA1", "HLA-DRB1",
    "STAT1", "JAK2",
    "CMKLR1"
  ),

  # Chromatin accessibility / open chromatin proxy
  # Ref: Flavahan et al., Science 2016
  Chromatin_Open = c(
    "ARID1A", "ARID1B", "ARID2",                   # SWI/SNF complex
    "SMARCA4", "SMARCB1", "SMARCC1", "SMARCC2",
    "PBRM1",
    "KAT2A", "KAT2B",                              # HATs (histone acetylation)
    "KAT6A", "KAT6B",
    "EP300", "CREBBP"
  ),

  # Chromatin silencing / closed chromatin proxy
  Chromatin_Closed = c(
    "SETDB1", "SETDB2",                             # H3K9me3
    "SUV39H1", "SUV39H2",
    "G9A", "EHMT2",
    "KDM5C",                                        # H3K4 demethylase
    "SIRT1", "SIRT2",                              # Class III HDACs
    "HP1A", "CBX1", "CBX3", "CBX5"               # Heterochromatin proteins
  )
)

cat("Gene sets defined:\n")
for (nm in names(gene_sets)) {
  n_found <- sum(gene_sets[[nm]] %in% rownames(log2fpkm_sym))
  cat(sprintf("  %-25s %2d / %2d genes found in expression matrix\n",
              nm, n_found, length(gene_sets[[nm]])))
}

## ── 4. GSVA / ssGSEA SCORING ─────────────────────────────────────────────────

cat("\nRunning GSVA (ssGSEA method)...\n")

# Convert to GeneSetCollection
gsc <- GeneSetCollection(
  mapply(function(genes, nm) GeneSet(genes, setName = nm),
         gene_sets, names(gene_sets))
)

# ssGSEA parameters
# method = "ssgsea": single-sample GSEA (Barbie et al., Nature 2009)
# method = "gsva":   kernel-based (Hänzelmann et al., BMC Bioinformatics 2013)
gsva_param <- ssgseaParam(
  exprData  = log2fpkm_sym,
  geneSets  = gsc,
  normalize = TRUE    # normalize to [-1, 1] range
)

gsva_scores <- tryCatch({
  gsva(gsva_param, verbose = TRUE)
}, error = function(e) {
  message("ssGSEA failed: ", conditionMessage(e))
  message("Falling back to GSVA kernel method...")
  gsva_param2 <- gsvaParam(exprData = log2fpkm_sym, geneSets = gsc)
  gsva(gsva_param2, verbose = TRUE)
})

cat("GSVA scores dimensions:", nrow(gsva_scores), "gene sets ×", ncol(gsva_scores), "samples\n")

# Transpose to samples × gene sets for downstream use
gsva_df <- as.data.frame(t(gsva_scores)) %>%
  rownames_to_column("sample_id") %>%
  mutate(patient_id = substr(sample_id, 1, 12))

saveRDS(gsva_scores, file.path(OUT_DIR, "epigenetic_gsva_scores.rds"))
fwrite(gsva_df,      file.path(OUT_DIR, "epigenetic_gsva_scores.csv"))
cat("✓ GSVA scores saved\n")

## ── 5. COMPUTE COMPOSITE EPIGENETIC AXIS SCORE ───────────────────────────────
## Epigenetic Score = MHC-I + IFN-response − HDAC_activity − Chromatin_closed
## Signs are assigned biologically:
##   (+) open/active: higher MHC-I, ISG, IFN-γ → more immunogenic
##   (−) repressive : higher HDAC, closed chromatin → more epigenetically silenced

cat("\nComputing composite Epigenetic Axis Score...\n")

epigenetic_score_df <- gsva_df %>%
  mutate(
    # z-scale each component first for equal contribution
    z_MHC_I    = scale(MHC_I_APM)[,1],
    z_MHC_II   = scale(MHC_II_APM)[,1],
    z_IFNg     = scale(IFNg_Response)[,1],
    z_ISG      = scale(ISG_TypeI)[,1],
    z_HDAC     = scale(HDAC_Activity)[,1],
    z_DNMT     = scale(DNMT_Activity)[,1],
    z_closed   = scale(Chromatin_Closed)[,1],
    z_open     = scale(Chromatin_Open)[,1],

    # Composite: positive = epigenetically open + immunogenic
    Epigenetic_Score =
      (z_MHC_I + z_MHC_II + z_IFNg + z_ISG + z_open) / 5 -
      (z_HDAC + z_DNMT + z_closed) / 3,

    # Tertile classification
    Epi_Tertile = cut(Epigenetic_Score,
                      breaks = quantile(Epigenetic_Score, c(0, 1/3, 2/3, 1), na.rm=TRUE),
                      labels = c("Epi_Low", "Epi_Mid", "Epi_High"),
                      include.lowest = TRUE)
  )

saveRDS(epigenetic_score_df, file.path(OUT_DIR, "epigenetic_axis_score.rds"))
fwrite(epigenetic_score_df,  file.path(OUT_DIR, "epigenetic_axis_score.csv"))
cat("✓ Epigenetic Axis Score saved\n")

## ── 6. DNA METHYLATION AT IMMUNE GENE PROMOTERS ──────────────────────────────

cat("\nAnalyzing DNA methylation at immune gene promoters...\n")

meth_se_path <- file.path(BASE_DIR, "methylation", "methylation_se.rds")

if (file.exists(meth_se_path)) {

  cat("  Loading methylation SummarizedExperiment...\n")
  meth_se <- readRDS(meth_se_path)
  beta_mat <- assay(meth_se)

  # Load 450K probe annotations
  data(Locations, package = "IlluminaHumanMethylation450kanno.ilmn12.hg19")
  data(Other,     package = "IlluminaHumanMethylation450kanno.ilmn12.hg19")
  anno450k <- cbind(as.data.frame(Locations), as.data.frame(Other))
  anno450k$probe_id <- rownames(anno450k)

  # Target immune / epigenetic genes for promoter methylation analysis
  immune_genes_of_interest <- c(
    # MHC-I APM
    "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP", "NLRC5",
    # MHC-II
    "CIITA", "HLA-DRA", "HLA-DRB1",
    # IFN signalling
    "JAK1", "JAK2", "STAT1", "IRF1",
    # Epigenetic regulators
    "HDAC1", "HDAC2", "EZH2", "DNMT3A", "DNMT1",
    # Immune checkpoints
    "CD274", "PDCD1", "CTLA4", "LAG3"
  )

  # Select promoter probes: TSS200 and TSS1500 positions
  promoter_probes <- anno450k %>%
    filter(UCSC_RefGene_Group %in% c("TSS200", "TSS1500") | grepl("TSS200|TSS1500", UCSC_RefGene_Group)) %>%
    mutate(gene_clean = gsub(";.*", "", UCSC_RefGene_Name)) %>%  # take first gene if multiple
    filter(gene_clean %in% immune_genes_of_interest) %>%
    filter(probe_id %in% rownames(beta_mat))

  cat("  Promoter probes found:", nrow(promoter_probes), "\n")
  cat("  Genes covered:", n_distinct(promoter_probes$gene_clean), "\n")

  if (nrow(promoter_probes) > 0) {

    # Extract beta values for these probes
    beta_promoter <- beta_mat[promoter_probes$probe_id, , drop = FALSE]

    # Compute per-gene mean methylation (averaging across promoter probes)
    gene_meth <- lapply(immune_genes_of_interest, function(g) {
      probes_g <- promoter_probes$probe_id[promoter_probes$gene_clean == g]
      if (length(probes_g) == 0) return(NULL)
      colMeans(beta_promoter[probes_g, , drop = FALSE], na.rm = TRUE)
    })
    names(gene_meth) <- immune_genes_of_interest
    gene_meth        <- Filter(Negate(is.null), gene_meth)

    meth_gene_mat <- do.call(rbind, gene_meth)  # genes × samples
    cat("  Gene methylation matrix:", nrow(meth_gene_mat), "genes ×", ncol(meth_gene_mat), "samples\n")

    # Per-sample MHC-I silencing score
    mhc_genes <- c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP")
    mhc_genes_avail <- intersect(mhc_genes, rownames(meth_gene_mat))
    ifn_genes        <- intersect(c("JAK1", "JAK2", "STAT1", "IRF1"),
                                   rownames(meth_gene_mat))

    meth_scores_df <- data.frame(
      sample_id             = colnames(meth_gene_mat),
      patient_id            = substr(colnames(meth_gene_mat), 1, 12),
      MHC_I_Methylation     = colMeans(meth_gene_mat[mhc_genes_avail, , drop=FALSE], na.rm=TRUE),
      IFN_Methylation       = if(length(ifn_genes) > 0)
                                colMeans(meth_gene_mat[ifn_genes, , drop=FALSE], na.rm=TRUE)
                              else NA_real_,
      CIITA_Methylation     = if("CIITA" %in% rownames(meth_gene_mat))
                                as.numeric(meth_gene_mat["CIITA",]) else NA_real_,
      EZH2_Methylation      = if("EZH2"  %in% rownames(meth_gene_mat))
                                as.numeric(meth_gene_mat["EZH2",])  else NA_real_
    ) %>%
      mutate(
        # MHC silencing index: high β at MHC-I promoters = epigenetic silencing
        MHC_Silencing_Index = scale(MHC_I_Methylation)[,1]
      )

    saveRDS(meth_gene_mat,  file.path(OUT_DIR, "mhc_methylation_matrix.rds"))
    saveRDS(meth_scores_df, file.path(OUT_DIR, "mhc_methylation_scores.rds"))
    fwrite(meth_scores_df,  file.path(OUT_DIR, "mhc_methylation_scores.csv"))

    cat("✓ MHC methylation scores saved\n")

    # ── Heatmap of promoter methylation ────────────────────────────────────
    tryCatch({
      # Downsample to 200 samples for visibility if needed
      n_samp <- min(200, ncol(meth_gene_mat))
      idx    <- sample(ncol(meth_gene_mat), n_samp)
      pdf(file.path(PLOT_DIR, "mhc_promoter_methylation_heatmap.pdf"),
          width = 14, height = 6)
      pheatmap(meth_gene_mat[, idx],
               color           = colorRampPalette(c("#4575B4", "white", "#D73027"))(100),
               breaks          = seq(0, 1, length.out = 101),
               cluster_cols    = TRUE,
               cluster_rows    = TRUE,
               show_colnames   = FALSE,
               main            = "Promoter Methylation (β) — Immune Genes\nTCGA-CESC",
               fontsize_row    = 9,
               border_color    = NA)
      dev.off()
      cat("✓ Methylation heatmap saved\n")
    }, error = function(e) message("Heatmap failed: ", e$message))

  } else {
    warning("No promoter probes matched — check probe annotation package version.")
  }

} else {
  cat("  Methylation SE not found — skipping methylation block.\n")
  cat("  (Run 01_TCGA_CESC_DataDownload.R first)\n")
  meth_scores_df <- NULL
}

## ── 7. VISUALIZATION ─────────────────────────────────────────────────────────

cat("\nGenerating plots...\n")

# 7a. GSVA score distributions
tryCatch({
  gsva_long <- gsva_df %>%
    select(-patient_id) %>%
    pivot_longer(-sample_id, names_to = "gene_set", values_to = "score")

  p_dist <- ggplot(gsva_long, aes(x = score, fill = gene_set)) +
    geom_density(alpha = 0.6, color = NA) +
    facet_wrap(~gene_set, scales = "free_y", ncol = 3) +
    scale_fill_brewer(palette = "Set2") +
    theme_bw(base_size = 11) +
    theme(legend.position = "none") +
    labs(title = "ssGSEA Score Distributions — Epigenetic Gene Sets",
         subtitle = "TCGA-CESC (n = primary tumors)",
         x = "ssGSEA Score", y = "Density")

  ggsave(file.path(PLOT_DIR, "gsva_score_distributions.pdf"),
         p_dist, width = 12, height = 8)
  cat("✓ Distribution plot saved\n")
}, error = function(e) message("Distribution plot failed: ", e$message))

# 7b. Epigenetic Score histogram
tryCatch({
  p_epi <- ggplot(epigenetic_score_df, aes(x = Epigenetic_Score, fill = Epi_Tertile)) +
    geom_histogram(bins = 40, color = "white", linewidth = 0.2) +
    scale_fill_manual(values = c("Epi_Low" = "#4575B4",
                                 "Epi_Mid" = "#FEE090",
                                 "Epi_High"= "#D73027")) +
    theme_bw(base_size = 12) +
    labs(title = "Epigenetic Axis Score Distribution",
         subtitle = "TCGA-CESC primary tumors",
         x = "Epigenetic Axis Score", y = "Number of Samples",
         fill = "Tertile")

  ggsave(file.path(PLOT_DIR, "epigenetic_axis_score_histogram.pdf"),
         p_epi, width = 8, height = 5)
  cat("✓ Epigenetic score histogram saved\n")
}, error = function(e) message("Histogram failed: ", e$message))

# 7c. Correlation heatmap of gene sets
tryCatch({
  cor_mat <- cor(t(gsva_scores), use = "pairwise.complete.obs")
  pdf(file.path(PLOT_DIR, "geneset_correlation_heatmap.pdf"), width = 7, height = 6)
  pheatmap(cor_mat,
           color        = colorRampPalette(c("#4575B4", "white", "#D73027"))(100),
           breaks       = seq(-1, 1, length.out = 101),
           display_numbers = TRUE,
           number_format = "%.2f",
           fontsize_number = 8,
           main         = "Gene Set Score Correlations\nTCGA-CESC")
  dev.off()
  cat("✓ Correlation heatmap saved\n")
}, error = function(e) message("Correlation heatmap failed: ", e$message))

## ── 8. SUMMARY ───────────────────────────────────────────────────────────────

cat("\n========== EPIGENETIC SCORING SUMMARY ==========\n")
cat("Samples scored:", nrow(epigenetic_score_df), "\n")
cat("Epigenetic Score — summary stats:\n")
print(summary(epigenetic_score_df$Epigenetic_Score))
cat("Tertile distribution:\n")
print(table(epigenetic_score_df$Epi_Tertile))

cat("\n✓ Step 2 complete. Outputs in:", normalizePath(OUT_DIR), "\n")
cat("  Next: Run 03_DDRScoring.R\n\n")

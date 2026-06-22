## =============================================================================
## ICA Score Pipeline — Step 8: CMap/LINCS Natural Compound Discovery
## Script: 08_CMap_Query.R
##
## Goal: Identify natural compounds that modulate the ICA Score
##       by querying Connectivity Map (CMap / LINCS) with ICA-derived
##       differential gene expression signatures
##
## Steps:
##   A. Compute DEGs: ICA-High vs. ICA-Low tumors (limma)
##   B. Build L1000 gene query signature (up/down ranked gene list)
##   C. Query CMap via cmapR (local LINCS GSE92742 data) OR clue.io API
##   D. Filter hits for natural/plant-derived compounds
##   E. Rank by multi-axis perturbation score
##   F. Visualize: connectivity score heatmap, top compound table
##
## Note on CMap access:
##   Option A (recommended): Download LINCS GSE92742 from GEO + use cmapR locally
##   Option B: Query via clue.io API (requires free account at clue.io)
##   This script implements both pathways.
##
## Inputs:
##   data/TCGA_CESC/rna/rna_se.rds
##   data/TCGA_CESC/scores/ica/ica_clusters.rds
##
## Outputs → data/TCGA_CESC/cmap/
##   degs_ICA_High_vs_Low.csv
##   cmap_query_signature.grp (top 150 up / top 150 down genes)
##   cmap_results.csv
##   natural_compound_hits.csv
##   plots/
## =============================================================================

## ── 0. PACKAGES ──────────────────────────────────────────────────────────────

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

pkgs_bioc <- c("limma", "edgeR", "SummarizedExperiment",
               "cmapR",           # CMap / LINCS data access
               "BiocParallel")
pkgs_cran <- c("tidyverse", "data.table", "pheatmap",
               "ggpubr", "ggrepel", "RColorBrewer", "httr", "jsonlite")

for (p in pkgs_bioc) if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p, ask=FALSE)
for (p in pkgs_cran) if (!requireNamespace(p, quietly=TRUE)) install.packages(p)

suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(SummarizedExperiment)
  library(tidyverse)
  library(data.table)
  library(pheatmap)
  library(ggrepel)
  library(httr)
  library(jsonlite)
})

## ── 1. PATHS ─────────────────────────────────────────────────────────────────

BASE_DIR <- file.path("data", "TCGA_CESC")
OUT_DIR  <- file.path(BASE_DIR, "cmap")
PLOT_DIR <- file.path(OUT_DIR, "plots")
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

## ── 2. LOAD DATA ─────────────────────────────────────────────────────────────

cat("Loading RNA-seq and ICA scores...\n")
rna_se <- readRDS(file.path(BASE_DIR, "rna", "rna_se.rds"))
ica_df <- readRDS(file.path(BASE_DIR, "scores", "ica", "ica_clusters.rds"))

# Extract count matrix
counts_mat <- assay(rna_se, "unstranded")

# Symbol mapping
gene_map <- as.data.frame(rowData(rna_se)) %>%
  rownames_to_column("gene_id") %>%
  select(gene_id, gene_name) %>%
  filter(!is.na(gene_name), gene_name != "")

## ── 3. DIFFERENTIAL EXPRESSION: ICA-High vs. ICA-Low ────────────────────────

cat("Running differential expression (ICA-High vs. ICA-Low)...\n")

# Map samples: RNAseq barcodes → patient_ids
rna_patients <- substr(colnames(rna_se), 1, 12)
ica_labeled  <- ica_df %>%
  filter(!is.na(ICA_Binary)) %>%
  select(patient_id, ICA_Binary, ICA_Score, ICA_State)

# Keep only samples with ICA labels, no duplicates (take primary tumor)
shared_pts <- intersect(rna_patients, ica_labeled$patient_id)
cat("  Patients with both RNA + ICA labels:", length(shared_pts), "\n")

# Select one sample per patient (first occurrence)
keep_idx <- match(shared_pts, rna_patients)
keep_idx <- keep_idx[!is.na(keep_idx)]

counts_sub   <- counts_mat[, keep_idx]
meta_sub     <- ica_labeled[match(substr(colnames(counts_sub), 1, 12),
                                   ica_labeled$patient_id), ]
rownames(meta_sub) <- colnames(counts_sub)

cat("  Samples in DE analysis:", nrow(meta_sub), "\n")
cat("  ICA-High:", sum(meta_sub$ICA_Binary == "ICA_High"), "\n")
cat("  ICA-Low: ", sum(meta_sub$ICA_Binary == "ICA_Low"),  "\n")

# ── 3a. edgeR normalization ──────────────────────────────────────────────────
dge <- DGEList(counts = counts_sub,
               group  = factor(meta_sub$ICA_Binary, levels = c("ICA_Low","ICA_High")))
dge <- dge[filterByExpr(dge), ]  # remove lowly expressed
dge <- calcNormFactors(dge, method = "TMM")

# ── 3b. Voom + limma ─────────────────────────────────────────────────────────
design <- model.matrix(~ ICA_Binary, data = meta_sub)
v      <- voom(dge, design, plot = FALSE)
fit    <- lmFit(v, design)
fit    <- eBayes(fit)

# Top table
de_results <- topTable(fit, coef = "ICA_BinaryICA_High",
                        number = Inf, sort.by = "P")

# Add gene symbols
de_results <- de_results %>%
  rownames_to_column("gene_id") %>%
  left_join(gene_map, by = "gene_id") %>%
  filter(!is.na(gene_name), gene_name != "") %>%
  arrange(adj.P.Val)

fwrite(de_results, file.path(OUT_DIR, "degs_ICA_High_vs_Low.csv"))
cat("  ✓ DE analysis complete:", nrow(de_results), "genes tested\n")
cat("  Significant DEGs (FDR < 0.05):", sum(de_results$adj.P.Val < 0.05, na.rm=TRUE), "\n")

## ── 4. BUILD CMap QUERY SIGNATURE ────────────────────────────────────────────

cat("\nBuilding CMap query signature...\n")

# CMap L1000: use landmark genes (~978 measured genes) when possible
# Otherwise use top DEGs ranked by t-statistic
# Standard query: top 150 up-regulated + top 150 down-regulated

N_QUERY <- 150  # genes per direction (standard CMap practice)

up_genes <- de_results %>%
  filter(logFC > 0, adj.P.Val < 0.05) %>%
  arrange(desc(t)) %>%
  head(N_QUERY) %>%
  pull(gene_name)

dn_genes <- de_results %>%
  filter(logFC < 0, adj.P.Val < 0.05) %>%
  arrange(t) %>%
  head(N_QUERY) %>%
  pull(gene_name)

cat("  Up-regulated genes for query:", length(up_genes), "\n")
cat("  Down-regulated genes for query:", length(dn_genes), "\n")

# Save as .grp files (CMap format — one gene per line)
writeLines(up_genes, file.path(OUT_DIR, "query_upregulated.grp"))
writeLines(dn_genes, file.path(OUT_DIR, "query_downregulated.grp"))

# Save ranked signature (for GSEA-based query)
ranked_sig <- de_results %>%
  select(gene_name, t) %>%
  arrange(desc(t))
fwrite(ranked_sig, file.path(OUT_DIR, "ranked_gene_signature.rnk"), col.names=FALSE, sep="\t")

cat("  ✓ Query signature files saved\n")

## ── 5. CMap QUERY — OPTION A: clue.io REST API ───────────────────────────────

cmap_api_query <- function(up_genes, dn_genes, api_key = Sys.getenv("CLUE_API_KEY"),
                            n_results = 500) {
  if (api_key == "" || is.null(api_key)) {
    cat("  CLUE_API_KEY not set. Get your free key at: https://clue.io\n")
    cat("  Set with: Sys.setenv(CLUE_API_KEY = 'your_key')\n")
    return(NULL)
  }

  cat("  Querying clue.io API...\n")

  # Build query body
  body <- list(
    tool_id  = "sig_gutc_tool",
    params   = list(
      pert_ids = list(),
      up_genes  = as.list(up_genes),
      down_genes = as.list(dn_genes),
      rn = n_results
    ),
    user_key = api_key
  )

  # Submit query
  res <- tryCatch(
    POST("https://api.clue.io/api/query",
         body    = toJSON(body, auto_unbox = TRUE),
         add_headers("Content-Type" = "application/json",
                     "user_key"      = api_key),
         timeout(120)),
    error = function(e) {
      message("  API request failed: ", e$message)
      return(NULL)
    }
  )

  if (is.null(res) || http_status(res)$category != "Success") {
    message("  API query failed")
    return(NULL)
  }

  content_parsed <- fromJSON(rawToChar(res$content), flatten = TRUE)
  return(content_parsed)
}

# Attempt API query
api_key <- Sys.getenv("CLUE_API_KEY")
if (api_key != "") {
  cmap_api_res <- cmap_api_query(up_genes, dn_genes, api_key)
  if (!is.null(cmap_api_res)) {
    saveRDS(cmap_api_res, file.path(OUT_DIR, "cmap_api_results.rds"))
    cat("  ✓ CMap API results saved\n")
  }
} else {
  cat("  CLUE_API_KEY not set — skipping API query\n")
  cat("  Manual query: Upload query_upregulated.grp + query_downregulated.grp\n")
  cat("  at https://clue.io/query\n\n")
}

## ── 6. CMap QUERY — OPTION B: Local LINCS data via cmapR ────────────────────

cat("Attempting local CMap query via cmapR...\n")

if (requireNamespace("cmapR", quietly = TRUE)) {
  library(cmapR)

  # LINCS Level 5 data (aggregated signatures)
  # Download from: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742
  # Files needed:
  #   GSE92742_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx
  #   GSE92742_Broad_LINCS_sig_info.txt
  #   GSE92742_Broad_LINCS_gene_info.txt

  lincs_gctx <- file.path("data", "LINCS", "GSE92742_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx")
  lincs_sig  <- file.path("data", "LINCS", "GSE92742_Broad_LINCS_sig_info.txt")
  lincs_gene <- file.path("data", "LINCS", "GSE92742_Broad_LINCS_gene_info.txt")

  if (file.exists(lincs_gctx)) {
    cat("  Loading LINCS GCTX data...\n")

    gene_info <- fread(lincs_gene)
    sig_info  <- fread(lincs_sig)

    # Find L1000 landmark gene IDs for our query genes
    lm_genes_up <- gene_info %>%
      filter(pr_gene_symbol %in% up_genes, pr_is_lm == 1) %>%
      pull(pr_gene_id) %>%
      as.character()

    lm_genes_dn <- gene_info %>%
      filter(pr_gene_symbol %in% dn_genes, pr_is_lm == 1) %>%
      pull(pr_gene_id) %>%
      as.character()

    cat("  L1000 landmark genes — up:", length(lm_genes_up),
        "down:", length(lm_genes_dn), "\n")

    if (length(lm_genes_up) + length(lm_genes_dn) >= 10) {

      # Load subset of GCTX (all sigs, landmark genes only)
      lm_ids <- c(lm_genes_up, lm_genes_dn)
      gctx_data <- parse_gctx(lincs_gctx, rid = lm_ids)
      mat <- gctx_data@mat

      # Compute connectivity score (Kolmogorov-Smirnov-based)
      # Positive score = compound induces similar transcriptional change
      # Negative score = compound induces INVERSE change (therapeutic candidate)
      cat("  Computing connectivity scores...\n")

      n_sigs  <- ncol(mat)
      ks_scores <- numeric(n_sigs)
      n_genes   <- nrow(mat)

      for (i in seq_len(n_sigs)) {
        sig_vec <- mat[, i]
        rank_all <- rank(sig_vec) / n_genes

        # Ranks of query genes
        up_ranks <- rank_all[lm_genes_up]
        dn_ranks <- rank_all[lm_genes_dn]

        # GSEA-like enrichment score (simplified)
        es_up <- mean(up_ranks, na.rm=TRUE) - 0.5
        es_dn <- mean(dn_ranks, na.rm=TRUE) - 0.5
        ks_scores[i] <- (es_up - es_dn) / 2  # normalized connectivity
      }

      # Build results table
      cmap_local_df <- sig_info %>%
        filter(sig_id %in% colnames(mat)) %>%
        mutate(connectivity_score = ks_scores[match(sig_id, colnames(mat))]) %>%
        arrange(connectivity_score)  # most negative = therapeutic candidate

      fwrite(cmap_local_df, file.path(OUT_DIR, "cmap_local_results.csv"))
      cat("  ✓ Local CMap results saved:", nrow(cmap_local_df), "signatures\n")

    }
  } else {
    cat("  LINCS GCTX file not found at:", lincs_gctx, "\n")
    cat("  Download from GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742\n")
  }
} else {
  cat("  cmapR not available — install with: BiocManager::install('cmapR')\n")
}

## ── 7. NATURAL COMPOUND FILTERING ────────────────────────────────────────────

cat("\nFiltering for natural / plant-derived compounds...\n")

# Curated list of natural compounds studied in cancer immunology/epigenetics
# with known mechanisms relevant to ICA axes
natural_compounds <- tribble(
  ~compound,        ~mechanism,                      ~target_axis,
  "curcumin",       "DNMT/HDAC inhibitor, NF-κB↓",  "Epigenetic+Immune",
  "resveratrol",    "SIRT1↑, PD-L1↓, IFN-γ↑",      "Epigenetic+Immune",
  "quercetin",      "HDAC inhibitor, JAK-STAT↑",     "Epigenetic+Immune",
  "epigallocatechin-3-gallate", "DNMT1↓, EGFR↓",    "Epigenetic",
  "berberine",      "MMR pathway, DNA damage",        "DDR",
  "sulforaphane",   "HDAC inhibitor, NRF2↑",         "Epigenetic",
  "apigenin",       "HDAC inhibitor, caspase↑",      "Epigenetic+Immune",
  "genistein",      "DNMT inhibitor, ER modulator",  "Epigenetic",
  "ursolic acid",   "STAT3↓, Treg↓",                "Immune",
  "andrographolide","NF-κB↓, IFN-γ↑, NLRP3↓",      "Immune",
  "ginsenoside Rg3","VEGF↓, PD-L1↓, NK activation", "Immune",
  "shikonin",       "PKM2↓, necroptosis, DAMPs↑",   "Immune+DDR",
  "artesunate",     "ROS, DNA damage, immune cell↑", "DDR+Immune",
  "luteolin",       "PI3K↓, HDAC↓, CTL↑",           "Epigenetic+Immune",
  "chrysin",        "DNMT↓, aromatase↓",             "Epigenetic",
  "baicalein",      "HDAC↓, JAK2↓",                  "Epigenetic+Immune",
  "wogonin",        "CDK inhibitor, FOXP3↓ (Treg)",  "Immune",
  "oridonin",       "NF-κB↓, ATM/γH2AX↑",           "DDR+Immune",
  "tanshinone IIA", "DNMT↓, MHC-I↑, IFN-γ↑",       "Epigenetic+Immune",
  "camptothecin",   "TOP1 inhibitor, cGAS-STING↑",  "DDR+Immune",
  "noscapine",      "tubulin, DNA repair modulation", "DDR",
  "parthenolide",   "NF-κB↓, DNMT1↓, γH2AX↑",      "Epigenetic+DDR+Immune",
  "thymoquinone",   "PARP↓, HDAC↓, p53↑",           "Epigenetic+DDR",
  "withaferin A",   "NF-κB↓, STAT3↓, HSP90↓",       "Immune",
  "piperine",       "DNMT↓, MHC↑, sensitizer",      "Epigenetic+Immune"
)

# Load CMap results if available
cmap_files <- c(
  file.path(OUT_DIR, "cmap_local_results.csv"),
  file.path(OUT_DIR, "cmap_api_results.csv")
)
cmap_available <- cmap_files[file.exists(cmap_files)]

if (length(cmap_available) > 0) {
  cmap_res <- fread(cmap_available[1])

  # Find natural compound hits in CMap results
  # CMap uses 'pert_iname' column for compound names
  name_col <- intersect(c("pert_iname","name","compound"), colnames(cmap_res))[1]

  if (!is.na(name_col)) {
    nat_hits <- cmap_res %>%
      filter(str_to_lower(.data[[name_col]]) %in%
               str_to_lower(natural_compounds$compound)) %>%
      left_join(natural_compounds,
                by = setNames("compound", name_col)) %>%
      arrange(connectivity_score)

    fwrite(nat_hits, file.path(OUT_DIR, "natural_compound_hits_cmap.csv"))
    cat("  ✓ Natural compound CMap hits saved:", nrow(nat_hits), "\n")
  }
}

# Save curated list with mechanistic annotation regardless
fwrite(natural_compounds, file.path(OUT_DIR, "natural_compounds_curated.csv"))

## ── 8. MULTI-AXIS PERTURBATION SCORING ───────────────────────────────────────
## Score compounds by how many ICA axes they are known to affect

cat("\nComputing multi-axis perturbation scores...\n")

multi_axis_scores <- natural_compounds %>%
  mutate(
    hits_Epi    = str_detect(target_axis, "Epigenetic") %>% as.integer(),
    hits_DDR    = str_detect(target_axis, "DDR")        %>% as.integer(),
    hits_Immune = str_detect(target_axis, "Immune")     %>% as.integer(),
    n_axes_targeted = hits_Epi + hits_DDR + hits_Immune,
    Priority_Rank   = rank(-n_axes_targeted, ties.method = "first")
  ) %>%
  arrange(Priority_Rank)

fwrite(multi_axis_scores, file.path(OUT_DIR, "natural_compound_priority_scores.csv"))
cat("✓ Multi-axis priority scores saved\n")
cat("\nTop priority natural compounds (targeting all 3 ICA axes):\n")
print(multi_axis_scores %>% filter(n_axes_targeted == 3) %>%
      select(compound, mechanism, n_axes_targeted))

## ── 9. VISUALIZATION ─────────────────────────────────────────────────────────

# 9a. Volcano plot: ICA-High vs Low DEGs
tryCatch({
  de_plot <- de_results %>%
    mutate(
      sig       = adj.P.Val < 0.05 & abs(logFC) > 1,
      direction = case_when(logFC > 1  & sig ~ "Up in ICA-High",
                            logFC < -1 & sig ~ "Down in ICA-High",
                            TRUE               ~ "NS")
    )

  top_labels <- de_plot %>% filter(sig) %>%
    arrange(adj.P.Val) %>% head(20)

  p_vol <- ggplot(de_plot, aes(x = logFC, y = -log10(adj.P.Val), color = direction)) +
    geom_point(size = 1, alpha = 0.5) +
    geom_text_repel(data = top_labels, aes(label = gene_name),
                    size = 3, max.overlaps = 15, box.padding = 0.3) +
    scale_color_manual(values = c("Up in ICA-High"   = "#D73027",
                                  "Down in ICA-High"  = "#4575B4",
                                  "NS"                = "grey70")) +
    geom_vline(xintercept = c(-1,1), linetype="dashed", color="grey50") +
    geom_hline(yintercept = -log10(0.05), linetype="dashed", color="grey50") +
    theme_bw(base_size=12) +
    labs(title="ICA-High vs. ICA-Low Differential Expression",
         x="log2 Fold Change", y="-log10(adj. P)", color=NULL)

  ggsave(file.path(PLOT_DIR, "DEG_volcano_ICA.pdf"), p_vol, width=9, height=7)
  cat("✓ Volcano plot saved\n")
}, error = function(e) message("Volcano failed: ", e$message))

# 9b. Top compound dotplot by multi-axis score
tryCatch({
  p_dot <- multi_axis_scores %>%
    head(20) %>%
    pivot_longer(c(hits_Epi, hits_DDR, hits_Immune),
                 names_to="Axis", values_to="Targeted") %>%
    mutate(Axis = gsub("hits_", "", Axis),
           compound = factor(compound, levels=rev(multi_axis_scores$compound[1:20]))) %>%
    ggplot(aes(x=Axis, y=compound, fill=factor(Targeted))) +
    geom_tile(color="white", linewidth=0.5) +
    scale_fill_manual(values=c("0"="grey90","1"="#D73027"),
                      labels=c("Not targeted","Targeted"),
                      name=NULL) +
    theme_bw(base_size=11) +
    theme(axis.text.x=element_text(angle=20,hjust=1)) +
    labs(title="Natural Compound Multi-Axis Coverage",
         subtitle="Red = axis targeted by compound's known mechanism",
         x="ICA Axis", y="Compound")

  ggsave(file.path(PLOT_DIR, "natural_compound_axis_coverage.pdf"),
         p_dot, width=7, height=8)
  cat("✓ Compound coverage plot saved\n")
}, error = function(e) message("Dotplot failed: ", e$message))

## ── 10. SUMMARY ──────────────────────────────────────────────────────────────

cat("\n========== CMap QUERY SUMMARY ==========\n")
cat("DEGs computed:", nrow(de_results), "\n")
cat("  FDR < 0.05:", sum(de_results$adj.P.Val < 0.05, na.rm=TRUE), "\n")
cat("  |logFC| > 1:", sum(abs(de_results$logFC) > 1 & de_results$adj.P.Val < 0.05, na.rm=TRUE), "\n")
cat("\nQuery signature:", length(up_genes), "up /", length(dn_genes), "down genes\n")
cat("\nTriple-axis natural compounds:\n")
print(multi_axis_scores %>% filter(n_axes_targeted==3) %>% select(compound, mechanism))
cat("\n✓ Step 8 complete. Outputs in:", normalizePath(OUT_DIR), "\n")
cat("  Manual CMap query: upload .grp files at https://clue.io/query\n")
cat("  Next: Run 09_PPI_Network.py\n\n")

## =============================================================================
## ICA Score Pipeline — Step 3: DDR Pathway Axis Scoring
## Script: 03_DDRScoring.R
##
## Computes:
##   A. GSVA pathway scores for HR, c-NHEJ, alt-EJ gene sets
##   B. DDR Axis Score = HR_score − (NHEJ_score + altEJ_score)
##   C. COSMIC mutational signatures via maftools (SBS3, SBS2/13, SBS6/15)
##   D. Correlation: DDR axis ↔ APOBEC/MMR/HRD signatures
##
## Inputs:
##   data/TCGA_CESC/rna/rna_se.rds
##   data/TCGA_CESC/mutations/maf_data.rds
##
## Outputs → data/TCGA_CESC/scores/ddr/
##   ddr_gsva_scores.rds / .csv
##   ddr_axis_score.rds  / .csv
##   cosmic_signatures.rds / .csv
##   ddr_signature_correlation.csv
## =============================================================================

## ── 0. PACKAGES ──────────────────────────────────────────────────────────────

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

pkgs_bioc <- c("GSVA", "GSEABase", "SummarizedExperiment",
               "limma", "maftools", "BSgenome.Hsapiens.UCSC.hg38")
pkgs_cran <- c("tidyverse", "data.table", "pheatmap",
               "ggpubr", "ggrepel", "RColorBrewer", "corrplot")

for (p in pkgs_bioc) if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p, ask=FALSE)
for (p in pkgs_cran) if (!requireNamespace(p, quietly=TRUE)) install.packages(p)

suppressPackageStartupMessages({
  library(GSVA)
  library(GSEABase)
  library(SummarizedExperiment)
  library(limma)
  library(maftools)
  library(tidyverse)
  library(data.table)
  library(pheatmap)
  library(ggpubr)
  library(ggrepel)
  library(corrplot)
})

## ── 1. PATHS ─────────────────────────────────────────────────────────────────

BASE_DIR <- file.path("data", "TCGA_CESC")
OUT_DIR  <- file.path(BASE_DIR, "scores", "ddr")
PLOT_DIR <- file.path(OUT_DIR, "plots")
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

## ── 2. LOAD DATA ─────────────────────────────────────────────────────────────

cat("Loading RNA-seq data...\n")
rna_se   <- readRDS(file.path(BASE_DIR, "rna", "rna_se.rds"))
fpkm_mat <- readRDS(file.path(BASE_DIR, "rna", "fpkm_matrix.rds"))

log2fpkm <- log2(fpkm_mat + 1)

# Symbol mapping
gene_map <- as.data.frame(rowData(rna_se)) %>%
  rownames_to_column("gene_id") %>%
  select(gene_id, gene_name) %>%
  filter(!is.na(gene_name), gene_name != "")

log2fpkm_sym <- log2fpkm[rownames(log2fpkm) %in% gene_map$gene_id, ]
rownames(log2fpkm_sym) <- gene_map$gene_name[match(rownames(log2fpkm_sym), gene_map$gene_id)]
log2fpkm_sym <- limma::avereps(log2fpkm_sym, ID = rownames(log2fpkm_sym))

cat("Loading MAF data...\n")
maf_df <- readRDS(file.path(BASE_DIR, "mutations", "maf_data.rds"))

## ── 3. DDR GENE SETS ─────────────────────────────────────────────────────────
## Curated from KEGG, Reactome, and published DDR reviews
## Ref: Jackson & Bartek, Nature 2009; Chatterjee & Walker, Oncogene 2017

ddr_gene_sets <- list(

  # Homologous Recombination (HR) — high-fidelity repair
  HR = c(
    "BRCA1", "BRCA2",                              # Core HR factors
    "RAD51", "RAD51B", "RAD51C", "RAD51D",         # Strand invasion
    "PALB2", "BARD1",                               # BRCA1 partners
    "RAD52", "RAD54L", "RAD54B",
    "RPA1", "RPA2", "RPA3",
    "RBBP8",                                        # CtIP / end resection
    "MRE11", "RAD50", "NBN",                        # MRN complex
    "BRIP1", "FANCM",                              # FA/BRCA pathway
    "CHEK1", "CHEK2",
    "ATM", "ATR"
  ),

  # Classical NHEJ (c-NHEJ) — error-prone end joining
  cNHEJ = c(
    "XRCC6",                                        # KU70
    "XRCC5",                                        # KU80
    "PRKDC",                                        # DNA-PKcs
    "LIG4",                                         # DNA Ligase IV
    "XRCC4",
    "NHEJ1",                                        # XLF
    "PAXX",
    "DCLRE1C",                                      # Artemis
    "POLL", "POLM"                                  # Pol lambda, Pol mu
  ),

  # Alternative End Joining (alt-EJ / microhomology-mediated EJ)
  altEJ = c(
    "POLQ",                                         # Pol theta — master alt-EJ
    "LIG3",                                         # DNA Ligase III
    "XRCC1",                                        # LIG3 scaffold
    "PARP1", "PARP2",                              # Alt-EJ initiation
    "FEN1",
    "PCNA",
    "MRE11",                                        # Also in HR / end resection
    "RBBP8"                                         # CtIP
  ),

  # Mismatch Repair (MMR)
  MMR = c(
    "MLH1", "MLH3",
    "MSH2", "MSH3", "MSH6",
    "PMS1", "PMS2",
    "EXO1",
    "PCNA", "RFC1"
  ),

  # Nucleotide Excision Repair (NER)
  NER = c(
    "XPC", "XPA", "XPB", "XPD",
    "ERCC1", "ERCC2", "ERCC3", "ERCC4", "ERCC5",
    "DDB1", "DDB2",
    "CSA", "CSB"
  ),

  # Base Excision Repair (BER)
  BER = c(
    "APEX1", "APEX2",
    "PARP1",
    "LIG3", "XRCC1",
    "POLB",
    "OGG1", "UNG",
    "NEIL1", "NEIL2", "NEIL3",
    "TDG", "MBD4"
  ),

  # DNA Damage Sensing / Checkpoint
  DDR_Checkpoint = c(
    "ATM", "ATR",
    "CHEK1", "CHEK2",
    "TP53", "MDM2",
    "CDKN1A",                                       # p21
    "H2AX",                                         # γH2AX marker
    "RIF1", "53BP1",                                # NHEJ-promoting DSB factors
    "TOPBP1", "ATRIP",
    "RAD9A", "HUS1", "RAD1"                         # 9-1-1 clamp
  ),

  # Fanconi Anemia pathway (crosslink repair, connects HR)
  FA_Pathway = c(
    "FANCA", "FANCB", "FANCC", "FANCD2",
    "FANCE", "FANCF", "FANCG", "FANCI",
    "FANCJ", "FANCL", "FANCM", "FANCN",
    "FANCP", "FANCQ", "FANCR", "FANCS",
    "FANCV", "FANCW",
    "BRCA1", "BRCA2", "PALB2"
  )
)

cat("DDR gene sets defined:\n")
for (nm in names(ddr_gene_sets)) {
  n <- sum(ddr_gene_sets[[nm]] %in% rownames(log2fpkm_sym))
  cat(sprintf("  %-20s %2d / %2d found\n", nm, n, length(ddr_gene_sets[[nm]])))
}

## ── 4. GSVA SCORING ──────────────────────────────────────────────────────────

cat("\nRunning ssGSEA for DDR pathway scores...\n")

gsc_ddr <- GeneSetCollection(
  mapply(function(genes, nm) GeneSet(genes, setName = nm),
         ddr_gene_sets, names(ddr_gene_sets))
)

gsva_param <- ssgseaParam(
  exprData  = log2fpkm_sym,
  geneSets  = gsc_ddr,
  normalize = TRUE
)

ddr_scores <- tryCatch(
  gsva(gsva_param, verbose = TRUE),
  error = function(e) {
    message("ssGSEA failed: ", e$message, "\nFalling back to GSVA kernel...")
    gsva(gsvaParam(log2fpkm_sym, gsc_ddr), verbose = TRUE)
  }
)

ddr_df <- as.data.frame(t(ddr_scores)) %>%
  rownames_to_column("sample_id") %>%
  mutate(patient_id = substr(sample_id, 1, 12))

## ── 5. DDR AXIS SCORE ────────────────────────────────────────────────────────
## DDR Axis Score: high HR = functional repair (potentially immunosuppressive)
## high alt-EJ/NHEJ = error-prone, neoantigen-generating, immunostimulatory
## For ICA: we frame the DDR axis as error-prone bias = immunostimulatory
##
## DDR_Axis = z(altEJ) + z(cNHEJ) − z(HR)

ddr_axis_df <- ddr_df %>%
  mutate(
    z_HR     = scale(HR)[,1],
    z_cNHEJ  = scale(cNHEJ)[,1],
    z_altEJ  = scale(altEJ)[,1],
    z_MMR    = scale(MMR)[,1],

    # DDR_Axis: positive = error-prone repair bias (NHEJ + alt-EJ dominant)
    DDR_Axis_Score = (z_cNHEJ + z_altEJ) / 2 - z_HR,

    # Sub-scores
    HR_Score    = z_HR,
    NHEJ_Score  = z_cNHEJ,
    AltEJ_Score = z_altEJ,
    MMR_Score   = z_MMR,

    # Error-prone fraction
    ErrProne_Fraction = (z_cNHEJ + z_altEJ) / (abs(z_HR) + abs(z_cNHEJ) + abs(z_altEJ) + 1e-6),

    DDR_Tertile = cut(DDR_Axis_Score,
                      breaks = quantile(DDR_Axis_Score, c(0,1/3,2/3,1), na.rm=TRUE),
                      labels = c("DDR_HR_High", "DDR_Mixed", "DDR_ErrProne"),
                      include.lowest = TRUE)
  )

saveRDS(ddr_scores,   file.path(OUT_DIR, "ddr_gsva_scores.rds"))
fwrite(ddr_df,        file.path(OUT_DIR, "ddr_gsva_scores.csv"))
saveRDS(ddr_axis_df,  file.path(OUT_DIR, "ddr_axis_score.rds"))
fwrite(ddr_axis_df,   file.path(OUT_DIR, "ddr_axis_score.csv"))
cat("✓ DDR axis scores saved\n")

## ── 6. COSMIC MUTATIONAL SIGNATURES via maftools ─────────────────────────────

cat("\nExtracting COSMIC mutational signatures...\n")

tryCatch({

  # Create maftools MAF object
  # maftools expects specific columns: Hugo_Symbol, Chromosome, Start_Position,
  # End_Position, Reference_Allele, Tumor_Seq_Allele2, Tumor_Sample_Barcode, Variant_Classification
  maf_obj <- read.maf(maf = maf_df, verbose = FALSE)

  cat("  MAF object loaded:", maf_obj@summary$summary[1], "samples\n")

  # ── 6a. Trinucleotide context & SBS signatures ──────────────────────────────
  # Requires BSgenome for trinucleotide context extraction
  if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {

    library(BSgenome.Hsapiens.UCSC.hg38)
    cat("  Generating trinucleotide mutation matrix (SBS)...\n")

    tnm <- tryCatch(
      trinucleotideMatrix(maf     = maf_obj,
                          ref_genome = "BSgenome.Hsapiens.UCSC.hg38",
                          prefix  = "chr",
                          add     = TRUE),
      error = function(e) {
        # Try hg19 if hg38 fails
        message("  hg38 failed, trying hg19...")
        if (requireNamespace("BSgenome.Hsapiens.UCSC.hg19", quietly=TRUE)) {
          library(BSgenome.Hsapiens.UCSC.hg19)
          trinucleotideMatrix(maf_obj,
                              ref_genome = "BSgenome.Hsapiens.UCSC.hg19",
                              prefix = "chr", add = TRUE)
        } else { stop(e) }
      }
    )

    # ── 6b. Decompose into COSMIC v3.3 SBS signatures ─────────────────────────
    cat("  Decomposing into COSMIC SBS signatures...\n")
    sig_result <- extractSignatures(mat     = tnm,
                                    nTry    = 5,
                                    plotBestFitRes = FALSE)

    # Compare to reference COSMIC signatures
    sig_comparison <- compareSignatures(nmfRes    = sig_result,
                                        sig_db    = "SBS_v3.3.2")

    # ── 6c. Estimate contributions of key signatures per sample ───────────────
    # Focus: SBS3 (HRD), SBS2/SBS13 (APOBEC), SBS6/SBS15/SBS26 (MMR-deficiency)
    sig_contributions <- sig_result$contributions  # signatures × samples

    cat("  Signatures extracted:", nrow(sig_contributions), "\n")

    # Map to COSMIC labels
    cosmic_map <- sig_comparison$best_match  # extracted sig → closest COSMIC

    saveRDS(sig_result,      file.path(OUT_DIR, "sig_result_nmf.rds"))
    saveRDS(sig_comparison,  file.path(OUT_DIR, "sig_comparison_cosmic.rds"))
    saveRDS(sig_contributions, file.path(OUT_DIR, "sig_contributions.rds"))
    fwrite(as.data.frame(t(sig_contributions)) %>% rownames_to_column("sample_id"),
           file.path(OUT_DIR, "sig_contributions.csv"))

    # ── 6d. Estimate COSMIC signature proportions with NNLS ──────────────────
    cat("  Computing COSMIC signature exposures (NNLS)...\n")
    cosmic_exposures <- tryCatch(
      signatureEnrichment(maf      = maf_obj,
                          sig_res  = sig_result),
      error = function(e) {
        message("  signatureEnrichment failed: ", e$message)
        NULL
      }
    )

    if (!is.null(cosmic_exposures)) {
      fwrite(cosmic_exposures, file.path(OUT_DIR, "cosmic_signature_exposures.csv"))
    }

    # ── 6e. Key signature per-sample scores ───────────────────────────────────
    # Pull specific COSMIC sigs of interest from contributions
    # Map extracted signatures to known COSMIC labels via correlation
    sig_cont_df <- as.data.frame(t(sig_contributions)) %>%
      rownames_to_column("sample_id") %>%
      mutate(patient_id = substr(sample_id, 1, 12))

    saveRDS(sig_cont_df, file.path(OUT_DIR, "cosmic_signatures_persample.rds"))
    cat("✓ COSMIC signatures extracted and saved\n")

    # ── 6f. Waterfall / oncoplot of top mutated genes ─────────────────────────
    tryCatch({
      pdf(file.path(PLOT_DIR, "oncoplot_top50.pdf"), width = 16, height = 10)
      oncoplot(maf = maf_obj, top = 50,
               clinicalFeatures = NULL,
               title = "TCGA-CESC Top 50 Mutated Genes")
      dev.off()
      cat("✓ Oncoplot saved\n")
    }, error = function(e) message("Oncoplot failed: ", e$message))

    # ── 6g. SBS signature plot ─────────────────────────────────────────────────
    tryCatch({
      pdf(file.path(PLOT_DIR, "mutational_signatures_SBS.pdf"), width = 14, height = 8)
      plotSignatures(sig_result, title_size = 1.2)
      dev.off()
      cat("✓ Signature plot saved\n")
    }, error = function(e) message("Signature plot failed: ", e$message))

  } else {
    cat("  BSgenome not available — skipping trinucleotide matrix.\n")
    cat("  Install with: BiocManager::install('BSgenome.Hsapiens.UCSC.hg38')\n")
  }

  # ── 6h. TMB per sample ────────────────────────────────────────────────────
  tmb_res <- tmb(maf = maf_obj, captureSize = 38)  # WES capture ~38 Mb
  if (!is.null(tmb_res)) {
    fwrite(tmb_res, file.path(OUT_DIR, "tmb_maftools.csv"))
    cat("✓ TMB computed and saved\n")
  }

  # ── 6i. Ti/Tv ratio ───────────────────────────────────────────────────────
  tryCatch({
    titv_res <- titv(maf = maf_obj, plot = FALSE, useSyn = TRUE)
    saveRDS(titv_res, file.path(OUT_DIR, "titv_result.rds"))
    fwrite(titv_res$fraction.contribution %>% rownames_to_column("sample_id"),
           file.path(OUT_DIR, "titv_fractions.csv"))
    cat("✓ Ti/Tv ratio saved\n")
  }, error = function(e) message("Ti/Tv failed: ", e$message))

}, error = function(e) {
  message("COSMIC signature extraction failed: ", e$message)
  message("Consider running SigProfilerExtractor via Python (07_MutSig_Neoantigen.py)")
})

## ── 7. CORRELATE DDR AXIS WITH MUTATIONAL SIGNATURES ────────────────────────

cat("\nCorrelating DDR axis with mutational signatures...\n")

tryCatch({

  sig_file <- file.path(OUT_DIR, "cosmic_signatures_persample.rds")

  if (file.exists(sig_file)) {
    sig_cont_df <- readRDS(sig_file)

    # Join DDR scores with signatures by patient_id
    ddr_sig_merged <- ddr_axis_df %>%
      select(patient_id, DDR_Axis_Score, HR_Score, NHEJ_Score, AltEJ_Score, MMR_Score) %>%
      inner_join(sig_cont_df, by = "patient_id")

    # Compute correlations
    ddr_cols <- c("DDR_Axis_Score", "HR_Score", "NHEJ_Score", "AltEJ_Score")
    sig_cols  <- setdiff(colnames(sig_cont_df), c("sample_id", "patient_id"))

    cor_results <- expand.grid(ddr_var = ddr_cols, sig_var = sig_cols,
                               stringsAsFactors = FALSE) %>%
      rowwise() %>%
      mutate(
        cor_r = cor(ddr_sig_merged[[ddr_var]],
                    ddr_sig_merged[[sig_var]],
                    use = "pairwise.complete.obs",
                    method = "spearman"),
        cor_p = cor.test(ddr_sig_merged[[ddr_var]],
                         ddr_sig_merged[[sig_var]],
                         method = "spearman")$p.value
      ) %>%
      ungroup() %>%
      mutate(p_adj = p.adjust(cor_p, method = "BH"))

    fwrite(cor_results, file.path(OUT_DIR, "ddr_signature_correlation.csv"))
    cat("✓ DDR-signature correlations saved\n")
  }

}, error = function(e) message("Correlation failed: ", e$message))

## ── 8. PLOTS ─────────────────────────────────────────────────────────────────

# DDR Axis Score histogram
tryCatch({
  p_ddr <- ggplot(ddr_axis_df, aes(x = DDR_Axis_Score, fill = DDR_Tertile)) +
    geom_histogram(bins = 40, color = "white", linewidth = 0.2) +
    scale_fill_manual(values = c("DDR_HR_High"  = "#1A9641",
                                 "DDR_Mixed"    = "#FEE08B",
                                 "DDR_ErrProne" = "#D73027")) +
    theme_bw(base_size = 12) +
    labs(title = "DDR Axis Score Distribution",
         subtitle = "Positive = error-prone bias (NHEJ/alt-EJ dominant)",
         x = "DDR Axis Score", y = "Count", fill = "DDR State")

  ggsave(file.path(PLOT_DIR, "ddr_axis_score_histogram.pdf"),
         p_ddr, width = 8, height = 5)
}, error = function(e) message("DDR histogram failed: ", e$message))

# HR vs. alt-EJ scatter
tryCatch({
  p_scatter <- ggplot(ddr_axis_df, aes(x = HR_Score, y = AltEJ_Score,
                                        color = DDR_Axis_Score)) +
    geom_point(alpha = 0.7, size = 1.5) +
    scale_color_gradient2(low = "#1A9641", mid = "#FEE08B", high = "#D73027",
                          midpoint = 0) +
    theme_bw(base_size = 12) +
    labs(title = "HR vs. alt-EJ Axis Scores",
         subtitle = "TCGA-CESC",
         x = "HR Score (ssGSEA z-score)",
         y = "alt-EJ Score (ssGSEA z-score)",
         color = "DDR Axis")

  ggsave(file.path(PLOT_DIR, "HR_vs_altEJ_scatter.pdf"),
         p_scatter, width = 7, height = 6)
}, error = function(e) message("Scatter failed: ", e$message))

## ── 9. SUMMARY ───────────────────────────────────────────────────────────────

cat("\n========== DDR SCORING SUMMARY ==========\n")
cat("Samples scored:", nrow(ddr_axis_df), "\n")
cat("DDR Axis Score — summary:\n")
print(summary(ddr_axis_df$DDR_Axis_Score))
cat("DDR Tertile distribution:\n")
print(table(ddr_axis_df$DDR_Tertile))

cat("\n✓ Step 3 complete. Outputs in:", normalizePath(OUT_DIR), "\n")
cat("  Next: Run 04_ImmuneScoring.R\n\n")

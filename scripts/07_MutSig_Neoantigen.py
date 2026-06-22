#!/usr/bin/env python3
"""
ICA Score Pipeline — Step 7: Mutational Signature + Neoantigen Analysis
Script: 07_MutSig_Neoantigen.py

Validates Hypothesis 2: NHEJ/alt-EJ bias correlates with neoantigen diversity

Steps:
  A. Run SigProfilerExtractor on TCGA-CESC MAF → COSMIC SBS signatures
  B. Map extracted sigs → known COSMIC v3.3 labels (SBS3, SBS2/13, SBS6)
  C. Load/correlate neoantigen burden with DDR axis score
  D. Test H2: alt-EJ score ~ neoantigen diversity (Spearman r + plot)
  E. Neoantigen prediction pipeline wrapper (pVACtools / MuPeXI instructions)

Requirements:
  pip install SigProfilerExtractor SigProfilerMatrixGenerator
  pip install pandas numpy scipy matplotlib seaborn statsmodels

Inputs:
  data/TCGA_CESC/mutations/maf_data.csv
  data/TCGA_CESC/scores/ddr/ddr_axis_score.csv
  data/TCGA_CESC/scores/ica/ica_clusters.csv

Outputs → data/TCGA_CESC/signatures/
  SigProfiler_output/       — full SigProfilerExtractor results
  cosmic_exposures.csv      — per-sample COSMIC SBS exposures
  ddr_neoantigen_corr.csv   — correlation table (H2)
  plots/                    — signature bar plots, scatter plots
"""

## ── 0. IMPORTS & SETUP ───────────────────────────────────────────────────────

import os
import sys
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import scipy.stats as stats
import matplotlib
matplotlib.use("Agg")  # non-interactive backend
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from pathlib import Path

# SigProfiler
try:
    from SigProfilerExtractor import sigpro as sig
    from SigProfilerMatrixGenerator import install as genInstall
    SIGPROFILER_AVAILABLE = True
except ImportError:
    print("SigProfilerExtractor not installed.")
    print("Install: pip install SigProfilerExtractor SigProfilerMatrixGenerator")
    SIGPROFILER_AVAILABLE = False

## ── 1. PATHS ─────────────────────────────────────────────────────────────────

BASE_DIR = Path("data/TCGA_CESC")
OUT_DIR  = BASE_DIR / "signatures"
PLOT_DIR = OUT_DIR / "plots"
OUT_DIR.mkdir(parents=True, exist_ok=True)
PLOT_DIR.mkdir(parents=True, exist_ok=True)

## ── 2. LOAD DATA ─────────────────────────────────────────────────────────────

print("Loading MAF and DDR data...")
maf_df = pd.read_csv(BASE_DIR / "mutations" / "maf_data.csv", low_memory=False)
ddr_df = pd.read_csv(BASE_DIR / "scores" / "ddr" / "ddr_axis_score.csv")
ica_df = pd.read_csv(BASE_DIR / "scores" / "ica" / "ica_clusters.csv")

print(f"  MAF rows: {len(maf_df):,}")
print(f"  DDR samples: {len(ddr_df)}")
print(f"  ICA samples: {len(ica_df)}")

# Extract patient IDs (first 12 chars of TCGA barcode)
maf_df["patient_id"] = maf_df["Tumor_Sample_Barcode"].str[:12]

## ── 3. SIGPROFILEREXTRACTOR ──────────────────────────────────────────────────

sigprofiler_out = OUT_DIR / "SigProfiler_output"

if SIGPROFILER_AVAILABLE:
    print("\nRunning SigProfilerExtractor...")

    # Install reference genome (only needed once)
    try:
        genInstall.install("GRCh38", rsync=False, bash=True)
    except Exception as e:
        print(f"  Genome install note: {e}")
        print("  If already installed, this is OK.")

    # SigProfilerExtractor requires a directory of VCF files OR a MAF file
    # Save MAF in the expected format
    maf_for_sig = OUT_DIR / "maf_for_sigprofiler.maf"
    maf_df.to_csv(maf_for_sig, sep="\t", index=False)

    # Run extraction
    # minimum_signatures / maximum_signatures: adjust based on preliminary analysis
    # CESC typically has 3–5 dominant signatures
    try:
        sig.sigProfilerExtractor(
            input_type           = "maf",
            out_put              = str(sigprofiler_out),
            input_data           = str(maf_for_sig),
            reference_genome     = "GRCh38",
            opportunity_genome   = "GRCh38",
            context_type         = "96",           # SBS 96-context
            minimum_signatures   = 1,
            maximum_signatures   = 10,
            nmf_replicates       = 100,
            num_of_processes     = 4,
            cosmic_version       = 3.3,            # Compare to COSMIC v3.3
            make_decomposition_plots = True,
            get_all_signature_matrices = True
        )
        print("  ✓ SigProfilerExtractor complete")
        SIGPROFILER_RAN = True

    except Exception as e:
        print(f"  SigProfilerExtractor error: {e}")
        SIGPROFILER_RAN = False
else:
    SIGPROFILER_RAN = False

## ── 4. PARSE SIGPROFILER OUTPUT ──────────────────────────────────────────────

cosmic_exp_df = None

if SIGPROFILER_RAN:
    print("\nParsing SigProfilerExtractor output...")

    # Find COSMIC decomposition file — path depends on optimal solution
    decomp_pattern = list(sigprofiler_out.rglob("COSMIC_*_Activities_refit.txt"))
    if not decomp_pattern:
        decomp_pattern = list(sigprofiler_out.rglob("*Activities*.txt"))

    if decomp_pattern:
        decomp_file = decomp_pattern[0]
        print(f"  Loading: {decomp_file.name}")
        cosmic_exp_df = pd.read_csv(decomp_file, sep="\t", index_col=0)
        cosmic_exp_df = cosmic_exp_df.T  # → samples × signatures
        cosmic_exp_df.index.name = "sample_id"
        cosmic_exp_df["patient_id"] = cosmic_exp_df.index.str[:12]

        cosmic_exp_df.to_csv(OUT_DIR / "cosmic_exposures.csv", index=True)
        print(f"  ✓ COSMIC exposures saved: {cosmic_exp_df.shape}")
    else:
        print("  COSMIC decomposition file not found — check SigProfiler output directory")

## ── 5. FALLBACK: ESTIMATE SIGNATURE PROXIES FROM MUTATION PATTERNS ───────────
## If SigProfilerExtractor is unavailable, compute surrogate measures
## from MAF data that approximate known COSMIC signatures

if cosmic_exp_df is None:
    print("\nComputing signature proxy measures from MAF...")

    def compute_titv(maf):
        """Ti/Tv ratio and C>T at CpG (SBS1 proxy)."""
        transitions = {"C>T", "G>A", "A>G", "T>C"}
        maf = maf[maf["Variant_Type"] == "SNP"].copy()
        if len(maf) == 0:
            return {}
        maf["change"] = maf["Reference_Allele"] + ">" + maf["Tumor_Seq_Allele2"]
        maf["is_ti"] = maf["change"].isin(transitions)
        return {"Ti_Tv_ratio": maf["is_ti"].mean() / (1 - maf["is_ti"].mean() + 1e-6)}

    # APOBEC proxy: C>T and C>G at TCA/TCT context (SBS2/SBS13)
    # HRD proxy: deletions at microhomology (alt-EJ-like) (SBS3 surrogate)
    # MMR proxy: indel rate (SBS6/SBS15)

    sig_proxies = []
    for pid, grp in maf_df.groupby("patient_id"):
        snps   = grp[grp["Variant_Type"] == "SNP"]
        indels = grp[grp["Variant_Type"].isin(["INS","DEL"])]
        dels   = grp[grp["Variant_Type"] == "DEL"]

        n_total = len(grp)
        if n_total == 0:
            continue

        # APOBEC proxy: C>T / C>G mutations
        ct_rate = (snps["Reference_Allele"] == "C").mean() if len(snps) > 0 else 0

        # Indel rate — elevated in MMR deficiency
        indel_rate = len(indels) / n_total

        # Small deletion with microhomology proxy (crude)
        small_del_rate = len(dels[dels["Reference_Allele"].str.len() <= 3]) / (n_total + 1)

        # Ti/Tv
        titv = compute_titv(grp)

        sig_proxies.append({
            "patient_id"     : pid,
            "n_mutations"    : n_total,
            "TMB"            : n_total / 38.0,  # approx per Mb (WES ~38 Mb)
            "APOBEC_proxy"   : ct_rate,         # SBS2/SBS13 surrogate
            "MMR_proxy"      : indel_rate,       # SBS6/SBS15 surrogate
            "HRD_proxy"      : small_del_rate,   # SBS3 surrogate (crude)
            "Ti_Tv_ratio"    : titv.get("Ti_Tv_ratio", np.nan)
        })

    cosmic_exp_df = pd.DataFrame(sig_proxies)
    cosmic_exp_df.to_csv(OUT_DIR / "cosmic_signature_proxies.csv", index=False)
    print(f"  ✓ Signature proxies computed: {len(cosmic_exp_df)} patients")

## ── 6. MERGE WITH DDR AXIS SCORES ────────────────────────────────────────────

print("\nMerging signatures with DDR axis scores...")

# Standardize patient_id in ddr_df
ddr_df["patient_id"] = ddr_df["patient_id"].str[:12]

# Merge
merged = pd.merge(
    ddr_df[["patient_id","DDR_Axis_Score","HR_Score","NHEJ_Score","AltEJ_Score","MMR_Score"]],
    cosmic_exp_df,
    on="patient_id",
    how="inner"
)

# Merge with ICA
merged = pd.merge(merged, ica_df[["patient_id","ICA_Score","ICA_State"]], on="patient_id", how="left")

print(f"  Merged samples: {len(merged)}")

## ── 7. HYPOTHESIS 2 VALIDATION: NHEJ/alt-EJ ↔ NEOANTIGEN DIVERSITY ──────────
## Since actual neoantigen calls require HLA typing + pVACtools (see Step 7b),
## we use TMB (neoantigen surrogate) and APOBEC/HRD signatures as proxies

print("\nTesting Hypothesis 2: Error-prone DDR bias ↔ mutational diversity...")

# Define the mutation diversity / neoantigen surrogate column
# Priority: actual neoantigen count > TMB > mutation count
neo_col = None
for candidate in ["neoantigen_count", "TMB", "n_mutations", "APOBEC_proxy"]:
    if candidate in merged.columns:
        neo_col = candidate
        break

if neo_col is None:
    print("  No neoantigen / TMB column found — computing from MAF...")
    tmb_per_patient = maf_df.groupby("patient_id").size().reset_index(name="n_mutations")
    tmb_per_patient["TMB"] = tmb_per_patient["n_mutations"] / 38.0
    merged = pd.merge(merged, tmb_per_patient, on="patient_id", how="left")
    neo_col = "TMB"

print(f"  Using '{neo_col}' as neoantigen/diversity surrogate")

# Spearman correlations: DDR sub-scores vs. neoantigen proxy
ddr_cols = ["DDR_Axis_Score", "AltEJ_Score", "NHEJ_Score", "HR_Score", "MMR_Score"]
corr_results = []

for ddr_col in ddr_cols:
    if ddr_col not in merged.columns:
        continue
    subset = merged[[ddr_col, neo_col]].dropna()
    if len(subset) < 20:
        continue
    rho, pval = stats.spearmanr(subset[ddr_col], subset[neo_col])
    corr_results.append({
        "DDR_Variable"    : ddr_col,
        "Neo_Surrogate"   : neo_col,
        "Spearman_rho"    : round(rho, 4),
        "p_value"         : round(pval, 6),
        "n"               : len(subset)
    })

corr_df = pd.DataFrame(corr_results)
if len(corr_df) > 0:
    corr_df["p_adj_BH"] = corr_df["p_value"].rank() / len(corr_df) * corr_df["p_value"]
    corr_df.to_csv(OUT_DIR / "ddr_neoantigen_corr.csv", index=False)
    print("\n  H2 — DDR vs. Mutation Diversity Correlations:")
    print(corr_df.to_string(index=False))

## ── 8. SIGNATURE PLOTS ───────────────────────────────────────────────────────

print("\nGenerating signature plots...")

# 8a. alt-EJ Score vs. TMB scatter with regression
try:
    fig, ax = plt.subplots(figsize=(7, 6))
    x = merged["AltEJ_Score"].values
    y = np.log1p(merged[neo_col].values) if neo_col in ["TMB","n_mutations"] else merged[neo_col].values
    mask = ~(np.isnan(x) | np.isnan(y))
    x, y = x[mask], y[mask]

    ax.scatter(x, y, alpha=0.5, s=20, c=merged["DDR_Axis_Score"].values[mask],
               cmap="RdBu_r", edgecolors="none")
    m, b, r, p, se = stats.linregress(x, y)
    xline = np.linspace(x.min(), x.max(), 100)
    ax.plot(xline, m * xline + b, "r-", lw=2)
    ax.set_xlabel("alt-EJ Axis Score (ssGSEA)", fontsize=12)
    ax.set_ylabel(f"log({neo_col}+1)", fontsize=12)
    ax.set_title(f"H2: alt-EJ Bias vs. Mutational Diversity\n"
                 f"Spearman ρ={corr_df.loc[corr_df['DDR_Variable']=='AltEJ_Score','Spearman_rho'].values[0]:.3f}"
                 if len(corr_df) > 0 else "H2: alt-EJ Bias vs. Mutational Diversity",
                 fontsize=13)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "altEJ_vs_TMB_scatter.pdf", dpi=150, bbox_inches="tight")
    plt.close()
    print("  ✓ alt-EJ vs. TMB scatter saved")
except Exception as e:
    print(f"  Scatter plot failed: {e}")

# 8b. DDR Axis Score vs. ICA State violin
try:
    if "ICA_State" in merged.columns and merged["ICA_State"].notna().any():
        fig, ax = plt.subplots(figsize=(8, 5))
        states  = merged["ICA_State"].dropna().unique()
        colors  = {"ICA-I: Hot/Open":"#D73027", "ICA-II: DDR-deficient":"#FC8D59",
                   "ICA-III: Cold/Silenced":"#4575B4", "ICA-IV: Intermediate":"#91BFDB"}
        data_list = [merged.loc[merged["ICA_State"]==s, "DDR_Axis_Score"].dropna().values
                     for s in states if s in merged["ICA_State"].values]
        vp = ax.violinplot(data_list, positions=range(len(states)),
                           showmedians=True, showextrema=True)
        for patch, state in zip(vp["bodies"], states):
            patch.set_facecolor(colors.get(state, "grey"))
            patch.set_alpha(0.7)
        ax.set_xticks(range(len(states)))
        ax.set_xticklabels(states, rotation=20, ha="right")
        ax.set_ylabel("DDR Axis Score")
        ax.set_title("DDR Axis Score by ICA State")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        fig.tight_layout()
        fig.savefig(PLOT_DIR / "DDR_by_ICA_state_violin.pdf", dpi=150, bbox_inches="tight")
        plt.close()
        print("  ✓ DDR by ICA state violin saved")
except Exception as e:
    print(f"  Violin plot failed: {e}")

# 8c. Signature exposure heatmap
try:
    sig_cols = [c for c in cosmic_exp_df.columns if c.startswith("SBS") or
                c in ["APOBEC_proxy","MMR_proxy","HRD_proxy"]]
    if len(sig_cols) >= 2 and len(merged) > 10:
        heat_data = merged[sig_cols + ["DDR_Axis_Score"]].dropna()
        heat_data = heat_data.sort_values("DDR_Axis_Score")

        fig, ax = plt.subplots(figsize=(12, 5))
        sns.heatmap(heat_data[sig_cols].T,
                    cmap="YlOrRd",
                    ax=ax,
                    xticklabels=False,
                    yticklabels=True,
                    cbar_kws={"label":"Exposure"})
        ax.set_title("COSMIC Signature Exposures (Sorted by DDR Axis Score)")
        ax.set_xlabel("Samples (sorted by DDR Axis Score)")
        fig.tight_layout()
        fig.savefig(PLOT_DIR / "cosmic_signature_heatmap.pdf", dpi=150, bbox_inches="tight")
        plt.close()
        print("  ✓ Signature heatmap saved")
except Exception as e:
    print(f"  Heatmap failed: {e}")

## ── 9. NEOANTIGEN PREDICTION PIPELINE (WRAPPER + INSTRUCTIONS) ───────────────

print("""
╔══════════════════════════════════════════════════════════════════════════════╗
║  NEOANTIGEN PREDICTION — EXTERNAL TOOL INSTRUCTIONS                         ║
╠══════════════════════════════════════════════════════════════════════════════╣
║                                                                              ║
║  Step 1: HLA TYPING                                                          ║
║  ─────────────────                                                           ║
║  Tool: OptiType (faster, RNA-seq compatible)                                 ║
║    conda install -c bioconda optitype                                        ║
║    OptiTypePipeline.py -i tumor_R1.fq tumor_R2.fq --rna --prefix sample     ║
║                                                                              ║
║  Tool: POLYSOLVER (DNA-based, TCGA standard)                                 ║
║    shell_call_hla_type normal.bam Unknown 1 hg19 STDFQ 0 sample_dir         ║
║                                                                              ║
║  Step 2: VARIANT INPUT                                                       ║
║  ─────────────────────                                                       ║
║  For pVACtools: need per-sample VCF (not MAF)                                ║
║  Convert MAF → VCF using maf2vcf (maftools R) or vcf2maf reverse:           ║
║    Rscript -e "maftools::maf2maf(maf='sample.maf',outDir='vcf/')"            ║
║                                                                              ║
║  Step 3: NEOANTIGEN PREDICTION with pVACtools                                ║
║  ────────────────────────────────────────────                                ║
║    pip install pvactools                                                      ║
║    pvacseq run sample.vcf SAMPLE_ID \                                        ║
║      HLA-A*02:01,HLA-B*07:02,HLA-C*01:02 \                                  ║
║      NetMHCpan NetMHCIIpan \                                                 ║
║      output_dir/ \                                                           ║
║      -e1 8,9,10,11 -e2 12,13,14,15,16,17,18 \                               ║
║      --binding-threshold 500 \                                               ║
║      --normal-cov 5 --tdna-cov 10 --trna-cov 10 \                           ║
║      --pass-only                                                              ║
║                                                                              ║
║  Step 4: AGGREGATE NEOANTIGEN BURDEN PER PATIENT                            ║
║    → Count neoantigens per patient, join with ddr_axis_score.csv            ║
║    → Re-run correlation in block 7 above with actual neoantigen_count       ║
║                                                                              ║
║  Alternative (faster): MuPeXI                                                ║
║    pip install mupexi                                                        ║
║    mupexi.py -v sample.vcf -a HLA-A02:01,B07:02,C01:02 \                   ║
║               -t 500 -o sample_neoantigens.tsv                               ║
╚══════════════════════════════════════════════════════════════════════════════╝
""")

## ── 10. SUMMARY ──────────────────────────────────────────────────────────────

print("\n" + "="*60)
print("MUTATIONAL SIGNATURE SUMMARY")
print("="*60)
print(f"  Patients analyzed: {len(merged)}")
if len(corr_df) > 0:
    best = corr_df.loc[corr_df["Spearman_rho"].abs().idxmax()]
    print(f"\n  Strongest DDR-diversity correlation:")
    print(f"    {best['DDR_Variable']} vs. {best['Neo_Surrogate']}")
    print(f"    ρ = {best['Spearman_rho']:.4f}, p = {best['p_value']:.4e}")
print(f"\n  Outputs saved in: {OUT_DIR.resolve()}")
print("  Next: Run 08_CMap_Query.R")

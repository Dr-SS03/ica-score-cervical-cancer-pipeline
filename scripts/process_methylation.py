#!/usr/bin/env python3
"""
process_methylation.py — Build promoter methylation beta matrix from raw GDC files
Run after download_methylation_local.sh

Input:  data/TCGA_CESC/methylation/raw_files/  (gdc-client output)
Output: data/TCGA_CESC/methylation/tcga_cesc_methylation_promoter.csv.gz
        data/TCGA_CESC/methylation/mhc_silencing_index.csv

Requirements: pip install pandas numpy
Memory: ~8 GB RAM for full 312-sample beta matrix
"""

import os, glob, gzip, pandas as pd, numpy as np
from pathlib import Path

BASE     = Path("data/TCGA_CESC/methylation")
RAW_DIR  = BASE / "raw_files"
OUT_DIR  = BASE

# ── Promoter CpG probe list (TSS200 + TSS1500 from 450K annotation) ──────────
# We filter to promoter probes using the UCSC annotation embedded in each file.
# Column "Gene_Symbol" + "Composite Element REF" + beta value are key.

PROMOTER_TYPES = {"TSS200", "TSS1500", "1stExon"}

# MHC-I / immune gene targets for MHC_Silencing_Index
MHC_GENES = {
    "MHC_I_APM" : ["HLA-A","HLA-B","HLA-C","B2M","TAP1","TAP2","TAPBP","NLRC5"],
    "MHC_II_APM": ["HLA-DRA","HLA-DRB1","CIITA","HLA-DMA","HLA-DMB"],
    "IFN_Genes" : ["STAT1","IRF1","JAK1","IFNG","CXCL9","CXCL10"],
    "HDAC"      : ["HDAC1","HDAC2","HDAC3","HDAC6"],
    "DNMT"      : ["DNMT1","DNMT3A","DNMT3B"],
}
ALL_INTEREST_GENES = set(g for gs in MHC_GENES.values() for g in gs)

# ── Load patient manifest ────────────────────────────────────────────────────
manifest = pd.read_csv(BASE / "methylation_manifest.csv")
pat_map  = dict(zip(manifest["id"], manifest["patient_id"]))

# ── Stream each file: extract promoter probes only ───────────────────────────
print("Processing methylation files...")
all_files = sorted(RAW_DIR.rglob("*.txt"))
if not all_files:
    all_files = sorted(RAW_DIR.rglob("*.txt.gz"))
print(f"Found {len(all_files)} raw files")

# Build sparse structure: probe -> {patient: beta}
# We use two passes:
#   Pass 1: collect all promoter probe IDs
#   Pass 2: build the full matrix
# For memory efficiency, process all files once and accumulate

beta_mat  = {}   # probe_id -> {patient_id: beta}
probe_gene = {}  # probe_id -> gene_symbol

n_done = 0
for fp in all_files:
    # Derive patient ID from parent directory name (= file_id from gdc-client)
    fid     = fp.parent.name
    patient = pat_map.get(fid, fid[:12])

    try:
        if str(fp).endswith(".gz"):
            with gzip.open(fp, "rt") as f:
                lines = f.readlines()
        else:
            with open(fp, "r") as f:
                lines = f.readlines()

        # Header: Composite Element REF  Beta_value  Gene_Symbol  ...  UCSC_RefGene_Group
        hdr = lines[0].strip().split("\t")
        try:
            beta_idx  = hdr.index("Beta_value")
            gene_idx  = hdr.index("Gene_Symbol")
            group_idx = hdr.index("UCSC_RefGene_Group")
        except ValueError:
            # Some files have slightly different column names
            beta_idx  = 1
            gene_idx  = hdr.index("Gene_Symbol") if "Gene_Symbol" in hdr else 2
            group_idx = hdr.index("UCSC_RefGene_Group") if "UCSC_RefGene_Group" in hdr else 5

        for line in lines[1:]:
            parts = line.strip().split("\t")
            if len(parts) <= max(beta_idx, group_idx):
                continue
            probe_id = parts[0]
            beta_val = parts[beta_idx]
            gene     = parts[gene_idx].split(";")[0].strip() if gene_idx < len(parts) else ""
            groups   = set(parts[group_idx].split(";")) if group_idx < len(parts) else set()

            # Filter to promoter regions
            if not groups.intersection(PROMOTER_TYPES):
                continue

            # Parse beta value
            try:
                beta_float = float(beta_val)
            except (ValueError, TypeError):
                continue

            beta_mat.setdefault(probe_id, {})[patient] = beta_float
            if probe_id not in probe_gene and gene:
                probe_gene[probe_id] = gene

        n_done += 1
        if n_done % 30 == 0 or n_done == len(all_files):
            print(f"  [{n_done}/{len(all_files)}] probes accumulated: {len(beta_mat):,}")

    except Exception as e:
        print(f"  ERROR {fp.name}: {e}")
        continue

print(f"\nTotal promoter probes: {len(beta_mat):,}")
print(f"Total samples: {len(set(p for d in beta_mat.values() for p in d)):,}")

# ── Build DataFrame ──────────────────────────────────────────────────────────
print("Building beta matrix...")
beta_df = pd.DataFrame(beta_mat).T   # samples × probes → transpose to probes × samples
beta_df.index.name = "probe_id"
beta_df["gene"] = pd.Series(probe_gene)
beta_df = beta_df.set_index("gene", append=True)

# Save full promoter matrix
beta_df_out = beta_df.drop(columns=["gene"] if "gene" in beta_df.columns else [])
beta_df.to_csv(OUT_DIR / "tcga_cesc_methylation_promoter.csv.gz", compression="gzip")
print(f"Saved: tcga_cesc_methylation_promoter.csv.gz  {beta_df.shape}")

# ── MHC Silencing Index ──────────────────────────────────────────────────────
print("\nComputing MHC Silencing Index per sample...")

# Gene-level: mean beta across all promoter probes per gene
gene_beta = {}
for probe_id, d in beta_mat.items():
    gene = probe_gene.get(probe_id)
    if gene and gene in ALL_INTEREST_GENES:
        gene_beta.setdefault(gene, []).append(pd.Series(d))

gene_means = {}
for gene, series_list in gene_beta.items():
    combined = pd.concat(series_list, axis=1).mean(axis=1)
    gene_means[gene] = combined

gene_beta_df = pd.DataFrame(gene_means)  # samples × genes

# MHC_Silencing_Index = mean beta of MHC-I/APM genes (high beta = silenced)
mhc_genes_avail = [g for g in MHC_GENES["MHC_I_APM"] if g in gene_beta_df.columns]
if mhc_genes_avail:
    gene_beta_df["MHC_Silencing_Index"] = gene_beta_df[mhc_genes_avail].mean(axis=1)

hdac_genes_avail = [g for g in MHC_GENES["HDAC"] if g in gene_beta_df.columns]
if hdac_genes_avail:
    gene_beta_df["HDAC_Methylation"] = gene_beta_df[hdac_genes_avail].mean(axis=1)

gene_beta_df.index.name = "patient_id"
gene_beta_df.to_csv(OUT_DIR / "mhc_silencing_index.csv")
print(f"MHC silencing index saved: {gene_beta_df.shape}")
print(gene_beta_df[["MHC_Silencing_Index"]].describe() if "MHC_Silencing_Index" in gene_beta_df.columns else "")

print("\n=== Methylation processing complete ===")
print(f"Outputs in {OUT_DIR.resolve()}/")
print("  tcga_cesc_methylation_promoter.csv.gz  — full promoter beta matrix")
print("  mhc_silencing_index.csv                — per-sample MHC/immune gene methylation")
print("\nNext: use mhc_silencing_index.csv in 02_EpigeneticScoring.R")

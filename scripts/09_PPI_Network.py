#!/usr/bin/env python3
"""
ICA Score Pipeline — Step 9: PPI Network Analysis
Script: 09_PPI_Network.py

Goal: Map ICA regulatory nodes, identify hub targets, and overlay
      natural compound targets from curated databases

Steps:
  A. Query STRING DB API for ICA gene network
  B. Build PPI network with networkx
  C. Compute network centrality metrics (degree, betweenness, eigenvector)
  D. Identify hub genes (top centrality nodes) as therapeutic targets
  E. Overlay natural compound targets (HERB/BindingDB annotations)
  F. Score compounds by network connectivity (multi-hub targeting)
  G. Export: Cytoscape-ready XGMML, node/edge tables, hub target list

Requirements:
  pip install networkx pandas numpy requests matplotlib seaborn
  pip install pyvis  # interactive network visualization

Inputs:
  data/TCGA_CESC/cmap/natural_compound_priority_scores.csv
  data/TCGA_CESC/cmap/degs_ICA_High_vs_Low.csv

Outputs → data/TCGA_CESC/ppi/
  ica_network_edges.csv          — STRING edges
  ica_network_nodes.csv          — nodes + centrality scores
  hub_targets.csv                — top hub genes
  compound_network_scores.csv    — compound multi-hub connectivity
  plots/                         — static network figures
  ica_network.xgmml              — Cytoscape import file
"""

## ── 0. IMPORTS ───────────────────────────────────────────────────────────────

import os
import sys
import time
import json
import warnings
import requests
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import seaborn as sns
from pathlib import Path
from collections import defaultdict

warnings.filterwarnings("ignore")

## ── 1. PATHS ─────────────────────────────────────────────────────────────────

BASE_DIR = Path("data/TCGA_CESC")
OUT_DIR  = BASE_DIR / "ppi"
PLOT_DIR = OUT_DIR / "plots"
OUT_DIR.mkdir(parents=True, exist_ok=True)
PLOT_DIR.mkdir(parents=True, exist_ok=True)

## ── 2. ICA GENE UNIVERSE ─────────────────────────────────────────────────────

# Core genes across all 3 ICA axes
ICA_GENES = {
    # Epigenetic axis
    "Epigenetic": [
        "HDAC1","HDAC2","HDAC3","EZH2","SUZ12","EED",
        "DNMT1","DNMT3A","DNMT3B","DNMT3L",
        "SMARCA4","ARID1A","EP300","CREBBP",
        "NLRC5","HLA-A","HLA-B","HLA-C","B2M",
        "TAP1","TAP2","CIITA","TAPBP",
        "JAK1","STAT1","IRF1","IRF7"
    ],
    # DDR axis
    "DDR": [
        "BRCA1","BRCA2","RAD51","PALB2","BARD1",
        "ATM","ATR","CHEK1","CHEK2",
        "PRKDC","XRCC5","XRCC6","LIG4","XRCC4",  # c-NHEJ
        "POLQ","LIG3","XRCC1","PARP1","PARP2",     # alt-EJ
        "MRE11","RAD50","NBN",
        "MLH1","MSH2","MSH6","PMS2"                # MMR
    ],
    # Immune axis
    "Immune": [
        "PRF1","GZMA","GZMB","GNLY",
        "CD8A","CD8B","IFNG","FOXP3",
        "CD274","PDCD1","CTLA4","LAG3","HAVCR2","TIGIT",
        "IDO1","CXCL9","CXCL10","CXCL11",
        "STAT3","STAT1","IRF1","NF2","NFKB1","RELA",
        "CD4","IL2RA","TGFB1","IL10",
        "VEGFA","TGFB1"
    ]
}

all_genes = list(set(g for gs in ICA_GENES.values() for g in gs))
print(f"ICA gene universe: {len(all_genes)} unique genes")

## ── 3. STRING DB QUERY ───────────────────────────────────────────────────────

STRING_BASE = "https://string-db.org/api/json"
STRING_VER  = "12.0"

def query_string_interactions(genes, species=9606, min_score=400, chunk_size=100):
    """Query STRING DB for interactions among a gene list."""
    all_edges = []
    gene_chunks = [genes[i:i+chunk_size] for i in range(0, len(genes), chunk_size)]

    for chunk in gene_chunks:
        params = {
            "identifiers" : "%0d".join(chunk),
            "species"     : species,
            "limit"       : 0,
            "caller_identity": "ICA_score_pipeline"
        }
        try:
            r = requests.post(
                f"{STRING_BASE}/network",
                data = params,
                timeout = 60
            )
            r.raise_for_status()
            data = r.json()
            if data:
                all_edges.extend(data)
            time.sleep(0.5)  # respect API rate limits
        except Exception as e:
            print(f"  STRING query error: {e}")
            continue

    edges_df = pd.DataFrame(all_edges) if all_edges else pd.DataFrame()

    if len(edges_df) > 0 and "score" in edges_df.columns:
        edges_df["score_num"] = pd.to_numeric(edges_df["score"], errors="coerce")
        edges_df = edges_df[edges_df["score_num"] >= min_score / 1000]

    return edges_df


def query_string_enrichment(genes, species=9606):
    """Get STRING network enrichment stats."""
    params = {
        "identifiers" : "%0d".join(genes),
        "species"     : species,
        "caller_identity": "ICA_score_pipeline"
    }
    try:
        r = requests.post(f"{STRING_BASE}/enrichment", data=params, timeout=60)
        r.raise_for_status()
        return pd.DataFrame(r.json())
    except Exception as e:
        print(f"  STRING enrichment error: {e}")
        return pd.DataFrame()


print("\nQuerying STRING DB for ICA gene interactions (score ≥ 400)...")
edges_df = query_string_interactions(all_genes, min_score=400)

if len(edges_df) == 0:
    print("  No edges returned — using curated fallback network")
    # Curated fallback edges based on known biology
    fallback_edges = [
        # BRCA1-BRCA2-RAD51 HR complex
        ("BRCA1","BRCA2"), ("BRCA1","PALB2"), ("BRCA2","RAD51"), ("PALB2","BRCA2"),
        ("BRCA1","BARD1"), ("RAD51","BRCA2"),
        # HDAC-EZH2 epigenetic silencing
        ("HDAC1","HDAC2"), ("EZH2","SUZ12"), ("EZH2","EED"), ("HDAC1","EZH2"),
        # JAK-STAT IFN signalling
        ("JAK1","STAT1"), ("STAT1","IRF1"), ("IRF1","NLRC5"), ("NLRC5","HLA-A"),
        ("NLRC5","TAP1"), ("NLRC5","TAP2"), ("NLRC5","B2M"),
        # ATM-CHEK2 checkpoint
        ("ATM","CHEK2"), ("ATR","CHEK1"), ("ATM","BRCA1"), ("ATM","NBN"),
        ("MRE11","RAD50"), ("RAD50","NBN"),
        # PARP-POLQ alt-EJ
        ("PARP1","POLQ"), ("PARP1","LIG3"), ("LIG3","XRCC1"),
        # cNHEJ
        ("XRCC5","XRCC6"), ("PRKDC","XRCC5"), ("LIG4","XRCC4"),
        # PD-L1 regulation
        ("STAT1","CD274"), ("JAK1","CD274"), ("IRF1","CD274"),
        # Immune checkpoint network
        ("CD274","PDCD1"), ("CTLA4","CD80"), ("LAG3","CD8A"), ("HAVCR2","PDCD1"),
        # DNMT-HDAC silencing
        ("DNMT1","HDAC1"), ("DNMT3A","HDAC2"), ("DNMT3B","EZH2"),
        # IDO1-IFNG
        ("IDO1","IFNG"), ("IFNG","STAT1"), ("CXCL9","CXCR3"), ("CXCL10","CXCR3"),
        # Treg
        ("FOXP3","IL2RA"), ("FOXP3","CTLA4"), ("TGFB1","FOXP3"),
        # MLH1-MSH2 MMR
        ("MLH1","MSH2"), ("MSH2","MSH6"), ("MSH6","PMS2"),
        # NF-κB
        ("NFKB1","RELA"), ("RELA","CD274"), ("RELA","HDAC1"),
    ]
    edges_df = pd.DataFrame(fallback_edges, columns=["preferredName_A","preferredName_B"])
    edges_df["score_num"] = 0.8  # high-confidence fallback
    print(f"  Using {len(edges_df)} curated fallback edges")
else:
    print(f"  ✓ STRING returned {len(edges_df)} edges")

# Map STRING protein names to gene symbols
if "preferredName_A" in edges_df.columns:
    node_a_col = "preferredName_A"
    node_b_col = "preferredName_B"
else:
    node_a_col = edges_df.columns[2]  # adjust based on actual column names
    node_b_col = edges_df.columns[3]

edges_df.to_csv(OUT_DIR / "ica_network_edges.csv", index=False)
print(f"  Edges saved: {len(edges_df)}")

## ── 4. BUILD NETWORKX GRAPH ──────────────────────────────────────────────────

print("\nBuilding PPI network...")

G = nx.Graph()

# Add nodes with axis labels
for axis, genes in ICA_GENES.items():
    for gene in genes:
        if G.has_node(gene):
            G.nodes[gene]["axis"] += f",{axis}"
        else:
            G.add_node(gene, axis=axis)

# Add edges
for _, row in edges_df.iterrows():
    a = row[node_a_col]
    b = row[node_b_col]
    w = float(row.get("score_num", 0.5))
    if a != b:
        G.add_edge(a, b, weight=w, score=w)

print(f"  Nodes: {G.number_of_nodes()}")
print(f"  Edges: {G.number_of_edges()}")
print(f"  Connected components: {nx.number_connected_components(G)}")

# Keep largest connected component
lcc = max(nx.connected_components(G), key=len)
G_lcc = G.subgraph(lcc).copy()
print(f"  Largest component: {G_lcc.number_of_nodes()} nodes, {G_lcc.number_of_edges()} edges")

## ── 5. CENTRALITY ANALYSIS ───────────────────────────────────────────────────

print("\nComputing network centrality metrics...")

# Degree centrality
degree_cent    = nx.degree_centrality(G_lcc)
# Betweenness centrality — fraction of shortest paths passing through node
betweenness    = nx.betweenness_centrality(G_lcc, normalized=True, weight="weight")
# Closeness centrality — inverse of average shortest path length
closeness      = nx.closeness_centrality(G_lcc, distance="weight")
# PageRank — importance based on neighbor importance
pagerank       = nx.pagerank(G_lcc, alpha=0.85, weight="weight")
# Eigenvector centrality
try:
    eigen_cent = nx.eigenvector_centrality_numpy(G_lcc, weight="weight")
except Exception:
    eigen_cent = nx.degree_centrality(G_lcc)  # fallback

# Compile node table
node_data = []
for node in G_lcc.nodes():
    axis = G_lcc.nodes[node].get("axis", "Unknown")
    node_data.append({
        "gene"              : node,
        "axis"             : axis,
        "degree"           : G_lcc.degree(node),
        "degree_centrality": round(degree_cent.get(node, 0), 4),
        "betweenness"      : round(betweenness.get(node, 0), 4),
        "closeness"        : round(closeness.get(node, 0), 4),
        "pagerank"         : round(pagerank.get(node, 0), 4),
        "eigenvector"      : round(eigen_cent.get(node, 0), 4),
    })

node_df = pd.DataFrame(node_data)
node_df["hub_score"] = (
    node_df["degree_centrality"].rank(pct=True) * 0.25 +
    node_df["betweenness"].rank(pct=True)       * 0.35 +
    node_df["pagerank"].rank(pct=True)           * 0.25 +
    node_df["eigenvector"].rank(pct=True)        * 0.15
)
node_df = node_df.sort_values("hub_score", ascending=False)
node_df["hub_rank"] = range(1, len(node_df)+1)

node_df.to_csv(OUT_DIR / "ica_network_nodes.csv", index=False)
print("  ✓ Node centrality table saved")

# Identify hub genes (top 20)
hub_genes = node_df.head(20)
hub_genes.to_csv(OUT_DIR / "hub_targets.csv", index=False)
print("\n  Top 15 Hub Genes (ICA therapeutic targets):")
print(hub_genes[["gene","axis","degree","betweenness","hub_score"]].head(15).to_string(index=False))

## ── 6. COMPOUND-NETWORK CONNECTIVITY SCORING ─────────────────────────────────

print("\nScoring natural compounds by network hub connectivity...")

# Curated compound-target annotations (from HERB DB, TCMSP, BindingDB, literature)
compound_targets = {
    "curcumin"            : ["HDAC1","HDAC2","DNMT1","DNMT3A","NFKB1","RELA","STAT3",
                              "VEGFA","BRCA1","PARP1","TGFB1","CD274"],
    "resveratrol"         : ["SIRT1","HDAC1","DNMT3A","STAT3","CD274","PDCD1","NFKB1",
                              "BRCA1","ATM","CHEK1"],
    "quercetin"           : ["HDAC1","HDAC2","HDAC3","PI3K","STAT3","NFKB1",
                              "TGFB1","VEGFA","MMP9","BRCA1"],
    "epigallocatechin-3-gallate": ["DNMT1","DNMT3A","HDAC3","EZH2","NFKB1",
                                     "STAT3","VEGFA"],
    "berberine"           : ["PRKDC","PARP1","MLH1","MSH2","NFKB1","STAT3",
                              "DNMT1","HDAC1"],
    "sulforaphane"        : ["HDAC1","HDAC2","HDAC3","HDAC6","NRF2","DNMT3A",
                              "EZH2","BRCA1"],
    "parthenolide"        : ["NFKB1","RELA","DNMT1","HDAC1","PARP1","ATM"],
    "apigenin"            : ["HDAC1","HDAC2","STAT3","FOXP3","TGFB1","NFKB1"],
    "shikonin"            : ["PKM2","PARP1","NFKB1","MMP9","STAT3"],
    "artesunate"          : ["ATM","CHEK1","PARP1","NFKB1","VEGFA","STAT3"],
    "andrographolide"     : ["NFKB1","RELA","STAT3","TGFB1","CD274","IFNG"],
    "ginsenoside Rg3"     : ["VEGFA","STAT3","NFKB1","CD274","CD8A"],
    "tanshinone IIA"      : ["DNMT1","DNMT3A","CD274","JAK1","STAT1","NFKB1"],
    "wogonin"             : ["HDAC1","STAT3","FOXP3","IL2RA","NFKB1","TGFB1"],
    "thymoquinone"        : ["PARP1","HDAC1","DNMT1","ATM","BRCA1","NFKB1","STAT3"],
    "oridonin"            : ["NFKB1","RELA","ATM","STAT3","MMP9"],
    "luteolin"            : ["HDAC1","HDAC2","STAT3","NFKB1","VEGFA","CD274"],
    "withaferin A"        : ["NFKB1","RELA","STAT3","HSP90AB1","FOXP3","TGFB1"],
    "camptothecin"        : ["TOP1","PARP1","ATM","CHEK1","BRCA1"],
    "piperine"            : ["DNMT1","HDAC1","NFKB1","CYP3A4","STAT3"]
}

hub_gene_set = set(hub_genes["gene"].values)

compound_scores = []
for compound, targets in compound_targets.items():
    available_targets = [t for t in targets if t in G_lcc.nodes()]
    hub_targets_hit   = [t for t in available_targets if t in hub_gene_set]
    n_hubs_hit        = len(hub_targets_hit)
    n_targets_total   = len(available_targets)

    # Mean hub rank of targeted hubs (lower = better)
    if hub_targets_hit:
        mean_hub_rank = node_df.loc[node_df["gene"].isin(hub_targets_hit),
                                     "hub_rank"].mean()
        mean_hub_score = node_df.loc[node_df["gene"].isin(hub_targets_hit),
                                      "hub_score"].mean()
    else:
        mean_hub_rank  = np.nan
        mean_hub_score = 0

    # Axes covered
    axes_hit = set()
    for t in available_targets:
        if t in G_lcc.nodes():
            axes_hit.update(G_lcc.nodes[t].get("axis", "").split(","))

    compound_scores.append({
        "compound"            : compound,
        "n_targets_in_network": n_targets_total,
        "n_hub_targets"       : n_hubs_hit,
        "hub_targets"         : ", ".join(hub_targets_hit[:8]),
        "mean_hub_score"      : round(mean_hub_score, 4),
        "mean_hub_rank"       : round(mean_hub_rank, 1) if not np.isnan(mean_hub_rank) else np.nan,
        "axes_covered"        : ", ".join(sorted(a for a in axes_hit if a)),
        "n_axes"              : len(axes_hit)
    })

compound_score_df = pd.DataFrame(compound_scores)
compound_score_df = compound_score_df.sort_values(
    ["n_hub_targets","n_axes","mean_hub_score"],
    ascending=[False, False, False]
)
compound_score_df["final_rank"] = range(1, len(compound_score_df)+1)
compound_score_df.to_csv(OUT_DIR / "compound_network_scores.csv", index=False)

print("\n  Top compounds by network hub connectivity:")
print(compound_score_df.head(10)[
    ["compound","n_hub_targets","axes_covered","hub_targets"]
].to_string(index=False))

## ── 7. VISUALIZATION ─────────────────────────────────────────────────────────

print("\nGenerating network visualizations...")

# 7a. Hub gene centrality bar chart
try:
    fig, axes_plt = plt.subplots(1, 2, figsize=(14, 6))

    # Betweenness centrality
    top_bc = node_df.head(20)
    color_map = {"Epigenetic":"#4575B4", "DDR":"#1A9641", "Immune":"#D73027",
                 "Epigenetic,Immune":"#7B2D8B", "DDR,Immune":"#E65C00"}
    colors = [color_map.get(r, "grey") for r in top_bc["axis"]]

    axes_plt[0].barh(range(len(top_bc)), top_bc["betweenness"].values, color=colors)
    axes_plt[0].set_yticks(range(len(top_bc)))
    axes_plt[0].set_yticklabels(top_bc["gene"].values, fontsize=9)
    axes_plt[0].set_xlabel("Betweenness Centrality")
    axes_plt[0].set_title("Top 20 Hub Genes — Betweenness")
    axes_plt[0].invert_yaxis()

    # PageRank
    top_pr = node_df.sort_values("pagerank", ascending=False).head(20)
    colors2 = [color_map.get(r, "grey") for r in top_pr["axis"]]
    axes_plt[1].barh(range(len(top_pr)), top_pr["pagerank"].values, color=colors2)
    axes_plt[1].set_yticks(range(len(top_pr)))
    axes_plt[1].set_yticklabels(top_pr["gene"].values, fontsize=9)
    axes_plt[1].set_xlabel("PageRank")
    axes_plt[1].set_title("Top 20 Hub Genes — PageRank")
    axes_plt[1].invert_yaxis()

    # Legend
    legend_patches = [mpatches.Patch(color=v, label=k) for k,v in color_map.items()]
    fig.legend(handles=legend_patches, loc="lower center", ncol=3,
               fontsize=9, title="ICA Axis")
    fig.tight_layout(rect=[0,0.08,1,1])
    fig.savefig(PLOT_DIR / "hub_gene_centrality.pdf", dpi=150, bbox_inches="tight")
    plt.close()
    print("  ✓ Hub centrality plot saved")
except Exception as e:
    print(f"  Hub plot failed: {e}")

# 7b. Network spring layout plot
try:
    fig, ax = plt.subplots(figsize=(14, 12))
    pos = nx.spring_layout(G_lcc, k=0.8, iterations=50, seed=42)

    # Color by axis
    axis_colors = {"Epigenetic":"#4575B4","DDR":"#1A9641","Immune":"#D73027"}
    node_colors = []
    for n in G_lcc.nodes():
        ax_label = G_lcc.nodes[n].get("axis","")
        if "Epigenetic" in ax_label and "DDR" in ax_label:
            node_colors.append("#7B2D8B")
        elif "Epigenetic" in ax_label and "Immune" in ax_label:
            node_colors.append("#FF6B35")
        elif "Epigenetic" in ax_label:
            node_colors.append("#4575B4")
        elif "DDR" in ax_label:
            node_colors.append("#1A9641")
        elif "Immune" in ax_label:
            node_colors.append("#D73027")
        else:
            node_colors.append("grey")

    # Size by degree
    node_sizes = [50 + G_lcc.degree(n) * 30 for n in G_lcc.nodes()]

    # Edge weights
    edge_weights = [G_lcc[u][v].get("weight", 0.4) * 2 for u, v in G_lcc.edges()]

    nx.draw_networkx_edges(G_lcc, pos, alpha=0.3, width=edge_weights,
                            edge_color="grey", ax=ax)
    nx.draw_networkx_nodes(G_lcc, pos, node_color=node_colors,
                            node_size=node_sizes, alpha=0.85, ax=ax)

    # Label only top-hub nodes
    hub_labels = {n: n for n in hub_genes["gene"].head(25).values if n in G_lcc.nodes()}
    nx.draw_networkx_labels(G_lcc, pos, labels=hub_labels,
                             font_size=7, font_weight="bold", ax=ax)

    legend_patches = [
        mpatches.Patch(color="#4575B4", label="Epigenetic"),
        mpatches.Patch(color="#1A9641", label="DDR"),
        mpatches.Patch(color="#D73027", label="Immune"),
        mpatches.Patch(color="#7B2D8B", label="Epigenetic+DDR"),
        mpatches.Patch(color="#FF6B35", label="Epigenetic+Immune"),
    ]
    ax.legend(handles=legend_patches, loc="upper left", fontsize=10)
    ax.set_title("ICA Regulatory Network — PPI Interactions (STRING DB)\n"
                 "Node size ∝ degree; labeled nodes = top hubs", fontsize=13)
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "ICA_PPI_network.pdf", dpi=150, bbox_inches="tight")
    plt.close()
    print("  ✓ Network layout plot saved")
except Exception as e:
    print(f"  Network plot failed: {e}")

# 7c. Compound hub-targeting heatmap
try:
    top_compounds = compound_score_df.head(15)["compound"].values
    top_hubs      = hub_genes.head(20)["gene"].values

    heat_mat = np.zeros((len(top_hubs), len(top_compounds)))
    for j, compound in enumerate(top_compounds):
        targets = compound_targets.get(compound, [])
        for i, hub in enumerate(top_hubs):
            if hub in targets:
                heat_mat[i, j] = node_df.loc[node_df["gene"]==hub, "hub_score"].values[0] \
                                  if hub in node_df["gene"].values else 0

    fig, ax = plt.subplots(figsize=(12, 8))
    sns.heatmap(heat_mat,
                xticklabels=top_compounds,
                yticklabels=top_hubs,
                cmap="YlOrRd",
                ax=ax,
                linewidths=0.5,
                linecolor="white",
                cbar_kws={"label": "Hub Score"})
    ax.set_xticklabels(ax.get_xticklabels(), rotation=35, ha="right", fontsize=9)
    ax.set_title("Natural Compound × Hub Gene Coverage\n(Color = hub score of targeted node)")
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "compound_hub_heatmap.pdf", dpi=150, bbox_inches="tight")
    plt.close()
    print("  ✓ Compound-hub heatmap saved")
except Exception as e:
    print(f"  Heatmap failed: {e}")

## ── 8. EXPORT CYTOSCAPE-READY FILES ─────────────────────────────────────────

print("\nExporting Cytoscape-compatible files...")

# Node table (import as node attributes in Cytoscape)
cyto_nodes = node_df[["gene","axis","degree","betweenness","pagerank","hub_score","hub_rank"]].copy()
cyto_nodes.to_csv(OUT_DIR / "cytoscape_nodes.csv", index=False)

# Edge table (import as network)
if len(edges_df) > 0:
    cyto_edges = edges_df[[node_a_col, node_b_col]].copy()
    cyto_edges.columns = ["source","target"]
    if "score_num" in edges_df.columns:
        cyto_edges["weight"] = edges_df["score_num"].values
    cyto_edges.to_csv(OUT_DIR / "cytoscape_edges.csv", index=False)

print("  ✓ Cytoscape files saved")
print("  To visualize in Cytoscape:")
print("    1. File > Import > Network from File → cytoscape_edges.csv")
print("    2. File > Import > Table from File → cytoscape_nodes.csv")
print("    3. Map node size to 'degree', color to 'axis'")
print("    4. Install StringApp for direct STRING import:")
print("       Cytoscape > Apps > StringApp > Import → paste gene list")

## ── 9. STRING FUNCTIONAL ENRICHMENT ─────────────────────────────────────────

print("\nRunning STRING functional enrichment for hub genes...")
try:
    hub_gene_list = hub_genes["gene"].head(25).tolist()
    enrichment_df = query_string_enrichment(hub_gene_list)
    if len(enrichment_df) > 0:
        enrichment_df.to_csv(OUT_DIR / "hub_enrichment_string.csv", index=False)
        cat_cols = [c for c in ["category","description","fdr","number_of_genes"]
                    if c in enrichment_df.columns]
        top_terms = enrichment_df[cat_cols].head(20) if cat_cols else enrichment_df.head(20)
        print("  Top enriched terms for ICA hub genes:")
        print(top_terms.to_string(index=False))
        print("  ✓ Enrichment results saved")
    time.sleep(1)
except Exception as e:
    print(f"  Enrichment failed: {e}")

## ── 10. SUMMARY ──────────────────────────────────────────────────────────────

print(f"""
{'='*60}
PPI NETWORK ANALYSIS SUMMARY
{'='*60}
Network stats:
  Nodes    : {G_lcc.number_of_nodes()}
  Edges    : {G_lcc.number_of_edges()}
  Density  : {nx.density(G_lcc):.4f}
  Avg degree: {sum(d for n,d in G_lcc.degree()) / G_lcc.number_of_nodes():.1f}

Top 5 Hub Genes:
{node_df.head(5)[['gene','axis','degree','betweenness','hub_score']].to_string(index=False)}

Top 5 Compounds by Hub Connectivity:
{compound_score_df.head(5)[['compound','n_hub_targets','axes_covered']].to_string(index=False)}

Outputs: {OUT_DIR.resolve()}
Next: Run 10_ML_Classifier.py
""")

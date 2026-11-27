# Comparative Transcriptomic Analysis and Hub Gene Identification in Colorectal Cancer (GSE44076)

## 1. Overview
Reproducible transcriptomic analysis pipeline comparing primary colorectal tumor tissue ($n = 98$) against paired adjacent normal mucosa ($n = 98$) from NCBI GEO dataset **GSE44076** (`GPL13667`), followed by functional enrichment (GO/KEGG) and Protein-Protein Interaction (PPI) hub gene prioritization using Maximal Clique Centrality (MCC).

## 2. Key Results
- **Differentially Expressed Genes (DEGs):** 2,526 significant DEGs ($|\log_2\text{FC}| > 1$, BH-adjusted $p < 0.05$) out of 19,468 unique genes — **1,159 Upregulated** and **1,367 Downregulated**.
- **Top Enriched KEGG Pathways:** DNA replication (`hsa03030`, $\text{adj. } p = 2.76 \times 10^{-10}$), Cell cycle (`hsa04110`, $\text{adj. } p = 4.28 \times 10^{-7}$), and cytokine-cytokine receptor interaction (`hsa04061`).
- **Top 10 PPI Hub Genes (MCC Score):** *BYSL*, *NAT10*, *WDR12*, *UTP14A*, *GTPBP4*, *DDX56*, *RBM28*, *NOP58*, *WDR43*, and *HEATR1*.

## 3. Repository Structure
- `scripts/01_script.r` — GEO dataset retrieval, log2 normalization check, paired sample filtering, and `limma` DEG analysis.
- `scripts/02_viz_enrichment.r` — PCA, Volcano Plot, Top 40 Heatmap, and `clusterProfiler` GO/KEGG enrichment.
- `scripts/03_ppi_hub_and_overlap.r` — `STRINGdb` v12.0 PPI subnetwork construction, MCC hub gene ranking, and literature overlap comparison.
- `results/tables/` — Cleaned DEG tables, GO/KEGG enrichment results, and MCC hub gene rankings.
- `results/figures/` — High-resolution (300 dpi) PCA, Volcano, Heatmap, GO, and KEGG plots.

# Instalasi paket jika belum tersedia:
# BiocManager::install(c("clusterProfiler", "org.Hs.eg.db"))
# install.packages(c("ggplot2", "ggrepel", "pheatmap"))


library(GEOquery)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(clusterProfiler)
library(org.Hs.eg.db)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# Muat hasil DEG dari Tahap 1
deg_clean <- read.csv("results/tables/GSE44076_all_genes_clean.csv")
deg_sig   <- read.csv("results/tables/GSE44076_DEG_significant.csv")

# 1. VOLCANO PLOT (Standar Publikasi)
deg_clean <- deg_clean %>%
  mutate(Status = case_when(
    logFC > 1 & adj.P.Val < 0.05  ~ "Upregulated",
    logFC < -1 & adj.P.Val < 0.05 ~ "Downregulated",
    TRUE ~ "Not Significant"
  ))

top_labels <- deg_sig %>% head(15)

p_volcano <- ggplot(deg_clean, aes(x = logFC, y = -log10(adj.P.Val), color = Status)) +
  geom_point(alpha = 0.65, size = 1.5) +
  scale_color_manual(values = c("Downregulated" = "#2b5c8f",
                                "Not Significant" = "grey75",
                                "Upregulated" = "#c0392b")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey30") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey30") +
  geom_text_repel(data = top_labels, aes(label = Gene_Symbol),
                  size = 3.2, max.overlaps = 20, color = "black", fontface = "bold") +
  theme_minimal(base_size = 12) +
  labs(title = "Volcano Plot DEG Kanker Kolorektal (GSE44076)",
       subtitle = "Tumor Primer (n=98) vs. Normal Berpasangan (n=98) | |log2FC| > 1, FDR < 0.05",
       x = "log2 Fold Change (Tumor / Normal)",
       y = "-log10 Adjusted P-Value (BH)")

ggsave("results/figures/02_Volcano_plot.png", p_volcano, width = 8, height = 6, dpi = 300)

# 2. PCA & HEATMAP TOP 40 DEG
gset <- getGEO("GSE44076", GSEMatrix = TRUE, AnnotGPL = FALSE)[[1]]
expr_mat <- exprs(gset)
pheno <- pData(gset)

keep_idx <- grepl("Tumor|Normal", pheno$title, ignore.case = TRUE) &
            !grepl("Mucosa", pheno$title, ignore.case = TRUE)
expr_sub <- expr_mat[, keep_idx]
pheno_sub <- pheno[keep_idx, ]
group <- factor(ifelse(grepl("Tumor", pheno_sub$title, ignore.case = TRUE), "Tumor", "Normal"),
                levels = c("Normal", "Tumor"))

# PCA Plot
pca_res <- prcomp(t(na.omit(expr_sub)), scale. = TRUE)
pca_df <- data.frame(PC1 = pca_res$x[, 1], PC2 = pca_res$x[, 2], Group = group)
var_exp <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 2.5, alpha = 0.8) +
  stat_ellipse(level = 0.95) +
  scale_color_manual(values = c("Normal" = "#2b5c8f", "Tumor" = "#c0392b")) +
  theme_minimal(base_size = 12) +
  labs(title = "Principal Component Analysis (PCA) GSE44076",
       x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC2 (", var_exp[2], "%)"))

ggsave("results/figures/01_PCA_plot.png", p_pca, width = 7, height = 5.5, dpi = 300)

# Heatmap Top 20 Up + Top 20 Down
top20_up   <- deg_sig %>% filter(Regulation == "Upregulated") %>% head(20)
top20_down <- deg_sig %>% filter(Regulation == "Downregulated") %>% head(20)
top40 <- bind_rows(top20_up, top20_down)

mat_heat <- expr_sub[top40$ID, ]
rownames(mat_heat) <- top40$Gene_Symbol
annot_col <- data.frame(Condition = group)
rownames(annot_col) <- colnames(mat_heat)

png("results/figures/03_Heatmap_Top40_DEG.png", width = 2400, height = 2200, res = 300)
pheatmap(mat_heat,
         scale = "row",
         annotation_col = annot_col,
         annotation_colors = list(Condition = c(Normal = "#2b5c8f", Tumor = "#c0392b")),
         show_colnames = FALSE,
         clustering_method = "ward.D2",
         fontsize_row = 8,
         main = "Heatmap Ekspresi Top 40 DEG (GSE44076)")
dev.off()

# 3. ANALISIS PENGAYAAN GO (BP, CC, MF) & KEGG PATHWAY
entrez_map <- bitr(deg_sig$Gene_Symbol,
                   fromType = "SYMBOL",
                   toType = "ENTREZID",
                   OrgDb = org.Hs.eg.db)

ego_all <- enrichGO(gene          = entrez_map$ENTREZID,
                    OrgDb         = org.Hs.eg.db,
                    ont           = "ALL",
                    pAdjustMethod = "BH",
                    pvalueCutoff  = 0.05,
                    qvalueCutoff  = 0.05,
                    readable      = TRUE)

ekegg <- enrichKEGG(gene          = entrez_map$ENTREZID,
                    organism      = "hsa",
                    pAdjustMethod = "BH",
                    pvalueCutoff  = 0.05)

write.csv(as.data.frame(ego_all), "results/tables/GSE44076_GO_enrichment.csv", row.names = FALSE)
write.csv(as.data.frame(ekegg), "results/tables/GSE44076_KEGG_enrichment.csv", row.names = FALSE)

p_go <- dotplot(ego_all, split = "ONTOLOGY", showCategory = 5) +
  facet_grid(ONTOLOGY ~ ., scales = "free") +
  ggtitle("Gene Ontology (GO) Enrichment - DEG CRC (GSE44076)")
ggsave("results/figures/04_GO_enrichment.png", p_go, width = 9, height = 8, dpi = 300)

p_kegg <- dotplot(ekegg, showCategory = 12) +
  ggtitle("KEGG Pathway Enrichment - DEG CRC (GSE44076)")
ggsave("results/figures/05_KEGG_enrichment.png", p_kegg, width = 8.5, height = 6, dpi = 300)

# 4. EKSPOR INPUT UNTUK STRING / CYTOSCAPE (Top 300 DEG paling signifikan)
top300_symbols <- deg_sig %>% head(300) %>% pull(Gene_Symbol)
writeLines(top300_symbols, "results/tables/STRING_input_top300_DEG.txt")

cat("Selesai! Seluruh grafik tersimpan di results/figures/ dan tabel di results/tables/\n")
cat("\nTop 5 Jalur KEGG Terkaya:\n")
print(head(as.data.frame(ekegg)[, c("ID", "Description", "GeneRatio", "p.adjust", "Count")], 5))
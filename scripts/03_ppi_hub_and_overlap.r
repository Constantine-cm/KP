# Instalasi paket jika belum tersedia:
# BiocManager::install("STRINGdb")
# install.packages(c("igraph", "dplyr"))

library(STRINGdb)
library(igraph)
library(dplyr)

deg_sig <- read.csv("results/tables/GSE44076_DEG_significant.csv")
ekegg_df <- read.csv("results/tables/GSE44076_KEGG_enrichment.csv")

# 1. Cek Irisan dengan 10 Hub Genes Paper Dr. Wirawan (Irham et al., 2025)
wirawan_hubs <- c("EGFR", "PIK3CA", "JAK2", "MTOR", "JUN",
                  "ERBB2", "IGF2", "SRC", "MDM2", "PARP1")

overlap_hubs <- deg_sig %>%
  filter(Gene_Symbol %in% wirawan_hubs) %>%
  dplyr::select(Gene_Symbol, logFC, AveExpr, adj.P.Val, Regulation)

cat("=== Irisan DEG GSE44076 dengan 10 Hub Genes Paper Dr. Wirawan ===\n")
print(overlap_hubs)

cat("\n=== Jalur Terkait Paper Dr. Wirawan di Hasil KEGG GSE44076 ===\n")
print(ekegg_df %>%
        filter(grepl("PI3K-Akt|ErbB|MAPK|Ras|Pathways in cancer", Description, ignore.case = TRUE)) %>%
        dplyr::select(ID, Description, GeneRatio, p.adjust, Count))

# 2. Konstruksi Jejaring PPI (STRINGdb) pada Top 300 DEG
top300 <- deg_sig %>% head(300)
string_db <- STRINGdb$new(version = "12.0", species = 9606,
                          score_threshold = 700, network_type = "full")

mapped_genes <- string_db$map(top300, "Gene_Symbol", removeUnmappedRows = TRUE)
ppi_graph <- string_db$get_subnetwork(mapped_genes$STRING_id)

# Pemetaan kembali STRING_id ke Gene_Symbol
id_to_sym <- setNames(mapped_genes$Gene_Symbol, mapped_genes$STRING_id)
V(ppi_graph)$symbol <- id_to_sym[V(ppi_graph)$name]

# 3. Perhitungan Skor MCC (Maximal Clique Centrality) seperti cytoHubba
calc_mcc <- function(g) {
  cliques <- max_cliques(g)
  mcc_scores <- numeric(vcount(g))
  for (clq in cliques) {
    k <- length(clq)
    val <- if (k <= 2) 1 else factorial(k - 1)
    mcc_scores[clq] <- mcc_scores[clq] + val
  }
  return(mcc_scores)
}

V(ppi_graph)$MCC <- calc_mcc(ppi_graph)
V(ppi_graph)$Degree <- degree(ppi_graph)

hub_table <- data.frame(
  Gene_Symbol = V(ppi_graph)$symbol,
  MCC_Score   = V(ppi_graph)$MCC,
  Degree      = V(ppi_graph)$Degree
) %>%
  left_join(top300[, c("Gene_Symbol", "logFC", "adj.P.Val", "Regulation")], by = "Gene_Symbol") %>%
  arrange(desc(MCC_Score), desc(Degree))

write.csv(hub_table, "results/tables/GSE44076_PPI_hub_genes_MCC.csv", row.names = FALSE)

cat("\n=== Top 10 Hub Genes Transkriptomik CRC (Skor MCC) ===\n")
print(head(hub_table, 10))
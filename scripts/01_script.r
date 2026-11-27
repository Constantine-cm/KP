library(GEOquery)
library(limma)
library(dplyr)
library(tidyr)
library(stringr)

# 1. Unduh dataset GSE44076 dari NCBI GEO
gset <- getGEO("GSE44076", GSEMatrix = TRUE, AnnotGPL = TRUE)[[1]]
expr_mat <- exprs(gset)
pheno <- pData(gset)
feat <- fData(gset)

# Cek log2 transformasi otomatis (standar GEO2R)
qx <- as.numeric(quantile(expr_mat, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE))
if ((qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)) {
  expr_mat[expr_mat <= 0] <- NaN
  expr_mat <- log2(expr_mat)
}

# 2. Filter sampel: Tumor Primer vs. Normal Berpasangan (Paired)
keep_idx <- grepl("Tumor|Normal", pheno$title, ignore.case = TRUE) &
            !grepl("Mucosa", pheno$title, ignore.case = TRUE)

expr_sub <- expr_mat[, keep_idx]
pheno_sub <- pheno[keep_idx, ]

group <- factor(ifelse(grepl("Tumor", pheno_sub$title, ignore.case = TRUE), "Tumor", "Normal"),
                levels = c("Normal", "Tumor"))

cat("Jumlah sampel per kelompok:\n")
print(table(group))

# 3. Analisis Diferensial dengan limma
design <- model.matrix(~ 0 + group)
colnames(design) <- c("Normal", "Tumor")

fit <- lmFit(expr_sub, design)
contrast_mat <- makeContrasts(Tumor_vs_Normal = Tumor - Normal, levels = design)
fit2 <- contrasts.fit(fit, contrast_mat)
fit2 <- eBayes(fit2)

deg_raw <- topTable(fit2, coef = "Tumor_vs_Normal", number = Inf, adjust.method = "BH")
deg_raw$ID <- rownames(deg_raw)

# 4. Pemetaan Simbol Gen & Pembersihan Pemisah "///" (Reproduksibel)
gene_col <- grep("^Gene Symbol$|Gene symbol|Symbol", colnames(feat), ignore.case = TRUE, value = TRUE)[1]
if (is.na(gene_col)) {
  stop("Kolom Gene Symbol tidak ditemukan. Kolom tersedia: ", paste(colnames(feat), collapse = ", "))
}

annot_df <- feat[, c("ID", gene_col)]
colnames(annot_df) <- c("ID", "Gene_Symbol")

deg_clean <- deg_raw %>%
  left_join(annot_df, by = "ID") %>%
  filter(!is.na(Gene_Symbol) & Gene_Symbol != "" & Gene_Symbol != "---") %>%
  mutate(Gene_Symbol = str_trim(str_split_fixed(Gene_Symbol, "///", 2)[, 1])) %>%
  filter(Gene_Symbol != "" & Gene_Symbol != "---") %>%
  group_by(Gene_Symbol) %>%
  slice_min(order_by = adj.P.Val, n = 1, with_ties = FALSE) %>%
  ungroup()

# 5. Penyaringan DEG Signifikan (|logFC| > 1 & adj.P.Val < 0.05)
deg_sig <- deg_clean %>%
  filter(abs(logFC) > 1 & adj.P.Val < 0.05) %>%
  mutate(Regulation = ifelse(logFC > 1, "Upregulated", "Downregulated")) %>%
  arrange(adj.P.Val)

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
write.csv(deg_clean, "results/tables/GSE44076_all_genes_clean.csv", row.names = FALSE)
write.csv(deg_sig, "results/tables/GSE44076_DEG_significant.csv", row.names = FALSE)

cat("\nTotal gen unik bersih:", nrow(deg_clean), "\n")
cat("Total DEG signifikan (|logFC| > 1 & adj.P.Val < 0.05):", nrow(deg_sig), "\n")
print(table(deg_sig$Regulation))
cat("\nTop 10 DEG berdasarkan adj.P.Val:\n")
print(head(deg_sig[, c("Gene_Symbol", "logFC", "AveExpr", "adj.P.Val", "Regulation")], 10))
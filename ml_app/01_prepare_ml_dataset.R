suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
})

cat("=== [1/4] Mengunduh / memuat GSE44076 dari NCBI GEO ===\n")
gse <- getGEO("GSE44076", GSEMatrix = TRUE, getGPL = TRUE)[[1]]
expr_mat <- exprs(gse)
meta <- pData(gse)

if (max(expr_mat, na.rm = TRUE) > 50) {
  cat("Mendeteksi skala non-log, menerapkan log2(x + 1)...\n")
  expr_mat <- log2(expr_mat + 1)
}

cat("=== [2/4] Memetakan Probe GPL13667 ke Gene Symbol ===\n")
symbols <- NULL
if (requireNamespace("hgu219.db", quietly = TRUE) &&
    requireNamespace("AnnotationDbi", quietly = TRUE)) {
  symbols <- AnnotationDbi::mapIds(
    hgu219.db::hgu219.db,
    keys = rownames(expr_mat),
    column = "SYMBOL",
    keytype = "PROBEID",
    multiVals = "first"
  )
} else {
  fdata <- fData(gse)
  sym_col <- grep("gene.?symbol|^symbol$", colnames(fdata), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(sym_col)) stop("Kolom Gene Symbol tidak ditemukan di fData(gse).")
  raw_sym <- as.character(fdata[rownames(expr_mat), sym_col])
  symbols <- trimws(sub("///.*$", "", raw_sym))
  symbols[symbols == "" | symbols == "---"] <- NA
}

valid <- !is.na(symbols) & symbols != ""
expr_gene <- limma::avereps(expr_mat[valid, , drop = FALSE], ID = symbols[valid])

panel_genes <- c(
  "NAT10", "BYSL", "WDR12", "UTP14A", "GTPBP4",
  "DDX56", "RBM28", "NOP58", "WDR43", "HEATR1",
  "EGFR", "PIK3CA", "JAK2"
)

missing_genes <- setdiff(panel_genes, rownames(expr_gene))
if (length(missing_genes) > 0) {
  stop(paste("Gen tidak ditemukan di matriks:", paste(missing_genes, collapse = ", ")))
}
cat("Seluruh 13 gen panel berhasil ditemukan!\n")

cat("=== [3/4] Mengekstrak Label Kondisi & ID Pasien ===\n")
type_col <- grep("sample.?type", colnames(meta), ignore.case = TRUE, value = TRUE)[1]
if (!is.na(type_col)) {
  cond_raw <- as.character(meta[[type_col]])
} else {
  cond_raw <- as.character(meta$source_name_ch1)
}

condition <- ifelse(grepl("tumor|tumour", cond_raw, ignore.case = TRUE), "Tumor",
             ifelse(grepl("normal", cond_raw, ignore.case = TRUE), "Normal",
             ifelse(grepl("mucosa|healthy", cond_raw, ignore.case = TRUE), "Mucosa", "Other")))

pid_col <- grep("individual|patient|subject|donor", colnames(meta), ignore.case = TRUE, value = TRUE)[1]
if (!is.na(pid_col)) {
  patient_id <- trimws(as.character(meta[[pid_col]]))
} else {
  patient_id <- gsub("(?i)colon|mucosa|normal|tumor|tumour|adjacent|paired|sample|tissue", "", as.character(meta$title), perl = TRUE)
  patient_id <- trimws(gsub("^[^A-Za-z0-9]+|[^A-Za-z0-9]+$", "", patient_id))
}

expr_panel <- t(expr_gene[panel_genes, , drop = FALSE])
df_all <- data.frame(
  sample_id  = rownames(meta),
  patient_id = patient_id,
  condition  = condition,
  label      = ifelse(condition == "Tumor", 1L, 0L),
  round(expr_panel, 5),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat("=== [4/4] Menyimpan Dataset ML ===\n")
df_paired <- df_all[df_all$condition %in% c("Normal", "Tumor"), ]
df_mucosa <- df_all[df_all$condition == "Mucosa", ]

write.csv(df_paired, "ml_app/data/GSE44076_ML_13genes.csv", row.names = FALSE)
write.csv(df_mucosa, "ml_app/data/GSE44076_healthy_mucosa_13genes.csv", row.names = FALSE)

cat("\n--- RINGKASAN VERIFIKASI ---\n")
cat("Total sampel berpasangan (Tumor + Normal):", nrow(df_paired), "\n")
print(table(df_paired$condition))
cat("\nDistribusi jumlah sampel per patient_id (seharusnya 98 pasien x 2 sampel):\n")
print(table(table(df_paired$patient_id)))
cat("\nTotal sampel Healthy Mucosa (uji spesifisitas tambahan):", nrow(df_mucosa), "\n")
cat("\nContoh 6 baris pertama:\n")
print(head(df_paired[, 1:7]))

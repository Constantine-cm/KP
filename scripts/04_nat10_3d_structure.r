library(bio3d)
library(ggplot2)
library(dplyr)

pdb_file <- "results/structures/NAT10_human_Q9H0A0.pdb"
if (!file.exists(pdb_file) || file.info(pdb_file)$size < 1000) {
  stop("File PDB belum terunduh dengan benar. Cek koneksi atau ukuran file.")
}

# 1. Baca struktur 3D dan inspeksi urutan asam amino
pdb <- read.pdb(pdb_file)
cat("Total atom:", nrow(pdb$atom), "| Total residu:", length(unique(pdb$atom$resno)), "\n")

# 2. Ekstrak koordinat atom residu kantong aktif Acetyl-CoA / Remodelin (GNAT domain)
pocket_resno <- c(629, 639, 641, 719, 722)
pocket_atoms <- pdb$atom %>%
  filter(resno %in% pocket_resno & elety == "CA") %>%
  dplyr::select(resno, resid, x, y, z, b) %>%
  rename(pLDDT_Confidence = b)

cat("\n=== Residu Kantong Aktif NAT10 (GNAT Binding Pocket) ===\n")
print(pocket_atoms)

# 3. Hitung Titik Pusat Grid Box untuk AutoDock Vina (Midpoint Active Site)
grid_center <- colMeans(pocket_atoms[, c("x", "y", "z")])
cat("\n=== Rekomendasi Grid Box AutoDock Vina untuk NAT10 ===\n")
cat(sprintf("Target   : Human NAT10 (UniProt: Q9H0A0)\n"))
cat(sprintf("Center_x : %.3f\n", grid_center["x"]))
cat(sprintf("Center_y : %.3f\n", grid_center["y"]))
cat(sprintf("Center_z : %.3f\n", grid_center["z"]))
cat("Size     : 20 x 20 x 20 Angstrom\n")

# 4. Visualisasi Profil Kepercayaan Struktur (pLDDT) & Lokasi Kantong Aktif
ca_atoms <- pdb$atom %>% filter(elety == "CA")
p_struct <- ggplot(ca_atoms, aes(x = resno, y = b)) +
  geom_line(color = "#2b5c8f", linewidth = 0.6) +
  annotate("rect", xmin = 558, xmax = 753, ymin = 0, ymax = 100,
           alpha = 0.12, fill = "#c0392b") +
  geom_point(data = pocket_atoms, aes(x = resno, y = pLDDT_Confidence),
             color = "#c0392b", size = 3) +
  geom_text(data = pocket_atoms,
            aes(x = resno, y = pLDDT_Confidence, label = paste0(resid, resno)),
            vjust = -1.1, size = 3, fontface = "bold") +
  theme_minimal(base_size = 12) +
  labs(title = "Profil Struktur 3D Human NAT10 (Q9H0A0) & Kantong Aktif GNAT",
       subtitle = "Area merah: Domain Katalitik GNAT (558-753) | Titik merah: Residu pengikat Remodelin/Acetyl-CoA",
       x = "Nomor Residu Asam Amino (1 - 1025)",
       y = "Skor Kepercayaan Struktural (pLDDT)")

ggsave("results/figures/06_NAT10_domain_active_site.png", p_struct, width = 9, height = 5, dpi = 300)

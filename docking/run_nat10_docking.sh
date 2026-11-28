#!/usr/bin/env bash
set -e

cd docking/02_target_NAT10

# 1. Saring file PDB AlphaFold agar murni baris ATOM saja
grep "^ATOM" NAT10_human_Q9H0A0.pdb > NAT10_clean.pdb

# 2. Konversi ke PDBQT (reseptor kaku) dan buang seluruh tag non-ATOM/HETATM
obabel NAT10_clean.pdb -O NAT10_receptor_raw.pdbqt -xr -p 7.4 --partialcharge gasteiger
grep -E "^(ATOM|HETATM)" NAT10_receptor_raw.pdbqt > NAT10_receptor.pdbqt
echo "Total baris atom pada NAT10_receptor.pdbqt: $(wc -l < NAT10_receptor.pdbqt)"

# 3. Buat ulang kedua file konfigurasi agar pasti tersedia
cat << 'CFG' > config_NAT10_Remodelin.txt
receptor = NAT10_receptor.pdbqt
ligand = Remodelin.pdbqt
center_x = -0.391
center_y = -12.644
center_z = -15.684
size_x = 20
size_y = 20
size_z = 20
exhaustiveness = 16
num_modes = 10
seed = 42
out = NAT10_Remodelin_out.pdbqt
CFG

cat << 'CFG' > config_NAT10_AvicequinoneC.txt
receptor = NAT10_receptor.pdbqt
ligand = Avicequinone_C.pdbqt
center_x = -0.391
center_y = -12.644
center_z = -15.684
size_x = 20
size_y = 20
size_z = 20
exhaustiveness = 16
num_modes = 10
seed = 42
out = NAT10_AvicequinoneC_out.pdbqt
CFG

echo ""
echo "=== [2/3] KONTROL POSITIF: NAT10 (Q9H0A0) + Remodelin ==="
vina --config config_NAT10_Remodelin.txt

echo ""
echo "=== [3/3] SENYAWA UJI: NAT10 (Q9H0A0) + Avicequinone C ==="
vina --config config_NAT10_AvicequinoneC.txt

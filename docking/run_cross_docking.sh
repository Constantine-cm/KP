#!/usr/bin/env bash
set -e

echo "=== [1/3] BENCHMARK: EGFR (5UGA) + Avicequinone C ==="
cd docking/01_validation_EGFR

if [ ! -s Avicequinone_C.pdbqt ]; then
  curl -fL "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/10563004/SDF?record_type=3d" -o Avicequinone_C.sdf || \
  curl -fL "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/10563004/SDF" -o Avicequinone_C.sdf
  obabel Avicequinone_C.sdf -O Avicequinone_C.pdbqt --gen3d --minimize --ff MMFF94 --steps 1000 -p 7.4 --partialcharge gasteiger
fi

cat << 'CFG' > config_EGFR_AvicequinoneC.txt
receptor = 5UGA_receptor.pdbqt
ligand = Avicequinone_C.pdbqt
center_x = 13.777
center_y = -3.416
center_z = -32.497
size_x = 20
size_y = 20
size_z = 20
exhaustiveness = 16
num_modes = 10
seed = 42
out = EGFR_AvicequinoneC_out.pdbqt
CFG

vina --config config_EGFR_AvicequinoneC.txt

echo ""
echo "=== [2/3] KONTROL POSITIF: NAT10 (Q9H0A0) + Remodelin ==="
cd ../02_target_NAT10
cp ../../results/structures/NAT10_human_Q9H0A0.pdb .
cp ../01_validation_EGFR/Avicequinone_C.pdbqt .

obabel NAT10_human_Q9H0A0.pdb -O NAT10_receptor.pdbqt -xr -p 7.4 --partialcharge gasteiger

curl -fL "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/44442376/SDF?record_type=3d" -o Remodelin.sdf || \
curl -fL "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/44442376/SDF" -o Remodelin.sdf
obabel Remodelin.sdf -O Remodelin.pdbqt --gen3d --minimize --ff MMFF94 --steps 1000 -p 7.4 --partialcharge gasteiger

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

vina --config config_NAT10_Remodelin.txt

echo ""
echo "=== [3/3] SENYAWA UJI: NAT10 (Q9H0A0) + Avicequinone C ==="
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

vina --config config_NAT10_AvicequinoneC.txt

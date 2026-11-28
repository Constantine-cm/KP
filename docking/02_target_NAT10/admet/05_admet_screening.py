import json
import urllib.request
import urllib.parse
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, QED, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

COMPOUNDS = [
    {"name": "Avicenol B",      "queries": ["name/Avicenol B", "name/Avicenol-B"]},
    {"name": "Avicenol C",      "queries": ["cid/44423356", "name/Avicenol C"]},
    {"name": "Avicequinone B",  "queries": ["name/Avicequinone B", "name/Avicequinone-B"]},
    {"name": "Avicequinone C",  "queries": ["cid/10563004", "name/Avicequinone C"]},
    {"name": "Remodelin",       "queries": ["cid/44442376", "name/Remodelin"]},
]

def fetch_pubchem(queries):
    for q in queries:
        kind, val = q.split("/", 1)
        url = (
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/{kind}/"
            f"{urllib.parse.quote(val)}/property/IsomericSMILES,CanonicalSMILES,ConnectivitySMILES,MolecularFormula/JSON"
        )
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=15) as resp:
                data = json.loads(resp.read().decode("utf-8"))
                prop = data["PropertyTable"]["Properties"][0]
                smiles = (
                    prop.get("IsomericSMILES")
                    or prop.get("CanonicalSMILES")
                    or prop.get("ConnectivitySMILES")
                )
                return prop.get("CID"), prop.get("MolecularFormula"), smiles
        except Exception:
            continue
    return None, None, None

# Siapkan katalog filter PAINS dan Brenk
pains_params = FilterCatalogParams()
pains_params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
pains_catalog = FilterCatalog(pains_params)

brenk_params = FilterCatalogParams()
brenk_params.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
brenk_catalog = FilterCatalog(brenk_params)

rows = []
for comp in COMPOUNDS:
    cid, formula, smiles = fetch_pubchem(comp["queries"])
    if not smiles:
        print(f"[PERINGATAN] Gagal mengambil SMILES untuk {comp['name']} dari PubChem.")
        continue

    mol = Chem.MolFromSmiles(smiles)
    mw = Descriptors.MolWt(mol)
    wlogp = Crippen.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    rotb = Lipinski.NumRotatableBonds(mol)
    fsp3 = rdMolDescriptors.CalcFractionCSP3(mol)
    qed_score = QED.qed(mol)

    lipinski_viol = sum([mw > 500, wlogp > 5, hbd > 5, hba > 10])
    veber_pass = (tpsa <= 140) and (rotb <= 10)

    # Estimasi zona BOILED-Egg (Daina & Zoete, 2016)
    hia_high = (wlogp <= 5.88) and (tpsa <= 131.6)
    bbb_perm = (wlogp >= -0.7) and (wlogp <= 5.0) and (tpsa <= 79.0)

    pains_match = pains_catalog.GetFirstMatch(mol)
    pains_alert = pains_match.GetDescription() if pains_match else "Clean (0)"

    brenk_match = brenk_catalog.GetFirstMatch(mol)
    brenk_alert = brenk_match.GetDescription() if brenk_match else "Clean (0)"

    rows.append({
        "Compound": comp["name"],
        "PubChem_CID": cid,
        "Formula": formula,
        "MW": round(mw, 2),
        "WLOGP": round(wlogp, 2),
        "TPSA": round(tpsa, 2),
        "HBD": hbd,
        "HBA": hba,
        "RotBonds": rotb,
        "Fsp3": round(fsp3, 2),
        "QED": round(qed_score, 3),
        "Lipinski_Viol": lipinski_viol,
        "Veber_Pass": veber_pass,
        "GI_Abs_Est": "High" if hia_high else "Low",
        "BBB_Est": "Yes" if bbb_perm else "No",
        "PAINS_Alert": pains_alert,
        "Brenk_Alert": brenk_alert,
        "SMILES": smiles,
    })

df = pd.DataFrame(rows)
df.to_csv("results/tables/ADMET_druglikeness_summary.csv", index=False)

pd.set_option("display.max_columns", None)
pd.set_option("display.width", 180)
print("\n=== HASIL SKRINING DRUG-LIKENESS & PAINS (RDKit) ===")
print(df.drop(columns=["SMILES"]).to_string(index=False))

print("\n=== DAFTAR SMILES (SIAP TEMPEL KE SWISSADME / ADMETLAB 3.0) ===")
for _, r in df.iterrows():
    print(f"{r['SMILES']}  {r['Compound']}")

# Plot Peta BOILED-Egg Sederhana (TPSA vs WLOGP)
fig, ax = plt.subplots(figsize=(8, 5.5), dpi=300)
ax.add_patch(Ellipse((71.05, 2.29), width=142.08, height=8.74, facecolor="#f4f6f7", edgecolor="#7f8c8d", linestyle="--", label="Zona Absorpsi Usus Tinggi (HIA)"))
ax.add_patch(Ellipse((38.12, 3.18), width=82.06, height=5.58, facecolor="#f9e79f", edgecolor="#d4ac0d", alpha=0.85, label="Zona Penetrasi BBB"))

for _, r in df.iterrows():
    color = "#c0392b" if r["Compound"] == "Avicequinone C" else ("#1b365d" if r["Compound"] == "Remodelin" else "#2e86c1")
    marker = "*" if r["Compound"] in ("Avicequinone C", "Remodelin") else "o"
    size = 180 if marker == "*" else 80
    ax.scatter(r["TPSA"], r["WLOGP"], c=color, marker=marker, s=size, zorder=5, edgecolors="black", linewidth=0.7)
    ax.annotate(r["Compound"], (r["TPSA"], r["WLOGP"]), xytext=(7, 5), textcoords="offset points", fontsize=9, fontweight="bold")

ax.set_xlim(0, 160)
ax.set_ylim(-2, 7)
ax.set_xlabel("TPSA (Å²)", fontsize=11)
ax.set_ylabel("WLOGP (Lipofilisitas)", fontsize=11)
ax.set_title("Profil Absorpsi & Permeabilitas (BOILED-Egg) Senyawa A. alba vs. Remodelin", fontsize=12, fontweight="bold")
ax.grid(True, linestyle=":", alpha=0.5)
ax.legend(loc="lower right", frameon=True)
plt.tight_layout()
plt.savefig("results/figures/07_ADMET_BOILED_Egg.png", dpi=300)
print("\nGrafik tersimpan di: results/figures/07_ADMET_BOILED_Egg.png")

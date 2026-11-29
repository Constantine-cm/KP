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
    {
        "name": "Avicenol B",
        "queries": ["inchikey/ZTVWLBMIFFSWBQ-UHFFFAOYSA-N", "name/4,9-dimethoxynaphtho[2,3-b]furan"],
        "fallback_smiles": "COc1c2ccccc2c(OC)c2occc12",
        "fallback_formula": "C14H12O3",
    },
    {
        "name": "Avicenol C",
        "queries": ["cid/44423356"],
        "fallback_smiles": "CC(C)(C1CC2=C(C3=CC=CC=C3C(=C2O1)OC)OC)O",
        "fallback_formula": "C17H20O4",
    },
    {
        "name": "Avicequinone B",
        "queries": ["cid/79740", "name/naphtho[2,3-b]furan-4,9-dione"],
        "fallback_smiles": "O=C1c2ccccc2C(=O)c2occc12",
        "fallback_formula": "C12H6O3",
    },
    {
        "name": "Avicequinone C",
        "queries": ["cid/10563004"],
        "fallback_smiles": "CC(C)(C1=CC2=C(O1)C(=O)C3=CC=CC=C3C2=O)O",
        "fallback_formula": "C15H12O4",
    },
    {
        "name": "Remodelin",
        "queries": ["cid/44442376"],
        "fallback_smiles": "C1CCC(=NNC2=NC(=CS2)C3=CC=C(C=C3)C#N)C1",
        "fallback_formula": "C15H14N4S",
    },
]

def fetch_pubchem(comp):
    for q in comp["queries"]:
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
    return "KNApSAcK/Lit", comp["fallback_formula"], comp["fallback_smiles"]

pains_params = FilterCatalogParams()
pains_params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
pains_catalog = FilterCatalog(pains_params)

brenk_params = FilterCatalogParams()
brenk_params.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
brenk_catalog = FilterCatalog(brenk_params)

rows = []
for comp in COMPOUNDS:
    cid, formula, smiles = fetch_pubchem(comp)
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
pd.set_option("display.width", 200)
print("\n=== HASIL SKRINING LENGKAP 5 SENYAWA (RDKit) ===")
print(df.drop(columns=["SMILES"]).to_string(index=False))

print("\n=== DAFTAR SMILES (SIAP TEMPEL KE SWISSADME / ADMETLAB 3.0) ===")
for _, r in df.iterrows():
    print(f"{r['SMILES']}  {r['Compound']}")

fig, ax = plt.subplots(figsize=(8.2, 5.6), dpi=300)
ax.add_patch(Ellipse((71.05, 2.29), width=142.08, height=8.74, facecolor="#f4f6f7", edgecolor="#7f8c8d", linestyle="--", label="Zona Absorpsi Usus Tinggi (HIA)"))
ax.add_patch(Ellipse((38.12, 3.18), width=82.06, height=5.58, facecolor="#f9e79f", edgecolor="#d4ac0d", alpha=0.85, label="Zona Penetrasi BBB"))

offsets = {
    "Avicenol B": (7, 5),
    "Avicenol C": (7, 5),
    "Avicequinone B": (7, -12),
    "Avicequinone C": (7, 5),
    "Remodelin": (7, 5),
}

for _, r in df.iterrows():
    color = "#c0392b" if r["Compound"] == "Avicequinone C" else ("#1b365d" if r["Compound"] == "Remodelin" else "#2e86c1")
    marker = "*" if r["Compound"] in ("Avicequinone C", "Remodelin") else "o"
    size = 190 if marker == "*" else 85
    ax.scatter(r["TPSA"], r["WLOGP"], c=color, marker=marker, s=size, zorder=5, edgecolors="black", linewidth=0.7)
    dx, dy = offsets.get(r["Compound"], (7, 5))
    ax.annotate(r["Compound"], (r["TPSA"], r["WLOGP"]), xytext=(dx, dy), textcoords="offset points", fontsize=9, fontweight="bold")

ax.set_xlim(0, 160)
ax.set_ylim(-2, 7)
ax.set_xlabel("TPSA (Å²)", fontsize=11)
ax.set_ylabel("WLOGP (Lipofilisitas)", fontsize=11)
ax.set_title("Profil Absorpsi & Permeabilitas (BOILED-Egg) 4 Senyawa A. alba vs. Remodelin", fontsize=11.5, fontweight="bold")
ax.grid(True, linestyle=":", alpha=0.5)
ax.legend(loc="lower right", frameon=True)
plt.tight_layout()
plt.savefig("results/figures/07_ADMET_BOILED_Egg.png", dpi=300)
print("\nGrafik lengkap tersimpan di: results/figures/07_ADMET_BOILED_Egg.png")

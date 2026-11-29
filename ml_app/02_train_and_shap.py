import json
import warnings
warnings.filterwarnings("ignore")

import joblib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import shap

from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupShuffleSplit, StratifiedGroupKFold, StratifiedKFold, train_test_split
from sklearn.metrics import (
    roc_auc_score, average_precision_score, accuracy_score,
    f1_score, confusion_matrix, roc_curve
)
from xgboost import XGBClassifier

HUB_GENES = ["NAT10", "BYSL", "WDR12", "UTP14A", "GTPBP4", "DDX56", "RBM28", "NOP58", "WDR43", "HEATR1"]
REF_GENES = ["EGFR", "PIK3CA", "JAK2"]
FEATURES = HUB_GENES + REF_GENES

df = pd.read_csv("ml_app/data/GSE44076_ML_13genes.csv")
df_healthy = pd.read_csv("ml_app/data/GSE44076_healthy_mucosa_13genes.csv")

print("=== [1/5] VERIFIKASI DATASET ===")
print(f"Total sampel berpasangan : {len(df)} | Missing values: {df[FEATURES].isna().sum().sum()}")
print(f"Distribusi kondisi       : {df['condition'].value_counts().to_dict()}")
n_patients = df["patient_id"].nunique()
print(f"Jumlah pasien unik       : {n_patients}")
print(f"Sampel mukosa sehat      : {len(df_healthy)}")

X = df[FEATURES].copy()
y = df["label"].astype(int).values
groups = df["patient_id"].astype(str).values

use_group_split = n_patients >= 20
if use_group_split:
    gss = GroupShuffleSplit(n_splits=1, test_size=0.20, random_state=42)
    train_idx, test_idx = next(gss.split(X, y, groups))
    cv_splitter = StratifiedGroupKFold(n_splits=5)
    split_mode = "Patient-Level Group Split (Anti-Data Leakage)"
else:
    print("[PERINGATAN] Jumlah patient_id unik terlalu sedikit, beralih sementara ke Stratified Split.")
    idx = np.arange(len(df))
    train_idx, test_idx = train_test_split(idx, test_size=0.20, stratify=y, random_state=42)
    cv_splitter = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    split_mode = "Stratified Split (Fallback)"

X_train, X_test = X.iloc[train_idx].reset_index(drop=True), X.iloc[test_idx].reset_index(drop=True)
y_train, y_test = y[train_idx], y[test_idx]
groups_train = groups[train_idx]

print(f"\nMode Pembagian Data      : {split_mode}")
print(f"Train: {len(X_train)} sampel ({pd.Series(groups_train).nunique()} pasien) | Test: {len(X_test)} sampel ({pd.Series(groups[test_idx]).nunique()} pasien)")

models = {
    "Logistic Regression (L2)": Pipeline([
        ("scaler", StandardScaler()),
        ("clf", LogisticRegression(C=1.0, max_iter=1000, random_state=42))
    ]),
    "Random Forest": Pipeline([
        ("scaler", StandardScaler()),
        ("clf", RandomForestClassifier(n_estimators=300, max_depth=5, random_state=42))
    ]),
    "XGBoost": Pipeline([
        ("scaler", StandardScaler()),
        ("clf", XGBClassifier(
            n_estimators=200, max_depth=3, learning_rate=0.05,
            subsample=0.8, colsample_bytree=0.8,
            eval_metric="logloss", random_state=42
        ))
    ]),
}

print("\n=== [2/5] EVALUASI 5-FOLD GROUP CV & HELD-OUT TEST SET ===")
results = {}
trained_models = {}

for name, pipe in models.items():
    cv_aucs, cv_f1s = [], []
    split_iter = cv_splitter.split(X_train, y_train, groups_train) if use_group_split else cv_splitter.split(X_train, y_train)
    for tr_i, va_i in split_iter:
        pipe.fit(X_train.iloc[tr_i], y_train[tr_i])
        va_prob = pipe.predict_proba(X_train.iloc[va_i])[:, 1]
        va_pred = (va_prob >= 0.5).astype(int)
        cv_aucs.append(roc_auc_score(y_train[va_i], va_prob))
        cv_f1s.append(f1_score(y_train[va_i], va_pred))

    pipe.fit(X_train, y_train)
    trained_models[name] = pipe

    te_prob = pipe.predict_proba(X_test)[:, 1]
    te_pred = (te_prob >= 0.5).astype(int)
    tn, fp, fn, tp = confusion_matrix(y_test, te_pred).ravel()

    sens = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0

    results[name] = {
        "cv_roc_auc_mean": float(np.mean(cv_aucs)),
        "cv_roc_auc_std": float(np.std(cv_aucs)),
        "cv_f1_mean": float(np.mean(cv_f1s)),
        "test_roc_auc": float(roc_auc_score(y_test, te_prob)),
        "test_pr_auc": float(average_precision_score(y_test, te_prob)),
        "test_accuracy": float(accuracy_score(y_test, te_pred)),
        "test_f1": float(f1_score(y_test, te_pred)),
        "test_sensitivity": float(sens),
        "test_specificity": float(spec),
        "confusion_matrix": [[int(tn), int(fp)], [int(fn), int(tp)]],
    }

    r = results[name]
    print(
        f"  {name:<26s} | CV AUC: {r['cv_roc_auc_mean']:.4f} ± {r['cv_roc_auc_std']:.4f} "
        f"| Test AUC: {r['test_roc_auc']:.4f} | Acc: {r['test_accuracy']:.4f} "
        f"| Sens: {r['test_sensitivity']:.4f} | Spec: {r['test_specificity']:.4f}"
    )

best_name = max(results.keys(), key=lambda k: (results[k]["cv_roc_auc_mean"], results[k]["cv_f1_mean"]))
best_pipe = trained_models[best_name]
print(f"\n>>> Model Terbaik (berdasarkan CV ROC-AUC): {best_name}")

print("\n=== [3/5] UJI SPESIFISITAS EKSTERNAL (50 MUKOSA SEHAT MURNI) ===")
healthy_summary = {}
if len(df_healthy) > 0:
    X_h = df_healthy[FEATURES]
    h_prob = best_pipe.predict_proba(X_h)[:, 1]
    h_pred = (h_prob >= 0.5).astype(int)
    n_correct = int((h_pred == 0).sum())
    n_fp = int((h_pred == 1).sum())
    h_spec = n_correct / len(df_healthy)
    healthy_summary = {
        "n_samples": int(len(df_healthy)),
        "correctly_normal": n_correct,
        "false_positives": n_fp,
        "specificity": float(h_spec),
        "mean_risk_prob": float(np.mean(h_prob)),
        "max_risk_prob": float(np.max(h_prob)),
    }
    print(f"  Benar diprediksi Normal : {n_correct}/{len(df_healthy)} (Spesifisitas: {h_spec*100:.2f}%)")
    print(f"  False Positive          : {n_fp}/{len(df_healthy)}")
    print(f"  Rata-rata Prob. Risiko  : {np.mean(h_prob)*100:.2f}% (Maks: {np.max(h_prob)*100:.2f}%)")

print("\n=== [4/5] MENGHITUNG EXPLAINABLE AI (SHAP VALUES) ===")
def predict_risk_prob(X_arr):
    X_df = pd.DataFrame(X_arr, columns=FEATURES)
    return best_pipe.predict_proba(X_df)[:, 1]

masker = shap.maskers.Independent(X_train, max_samples=100)
explainer = shap.explainers.Permutation(predict_risk_prob, masker, seed=42)
shap_exp_test = explainer(X_test, max_evals=300)

mean_abs_shap = np.abs(shap_exp_test.values).mean(axis=0)
shap_rank = pd.DataFrame({
    "Gene": FEATURES,
    "Source": ["GSE44076 Hub" if g in HUB_GENES else "Paper Ref (A. alba)" for g in FEATURES],
    "Mean_Abs_SHAP": mean_abs_shap,
    "Normal_Mean": [float(df.loc[df["label"] == 0, g].mean()) for g in FEATURES],
    "Tumor_Mean": [float(df.loc[df["label"] == 1, g].mean()) for g in FEATURES],
}).sort_values("Mean_Abs_SHAP", ascending=False).reset_index(drop=True)

shap_rank["Delta_Log2"] = shap_rank["Tumor_Mean"] - shap_rank["Normal_Mean"]
print(shap_rank.to_string(index=False, float_format=lambda v: f"{v:.4f}"))

print("\n=== [5/5] MENYIMPAN ARTEFAK MODEL & GRAFIK ===")
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8), dpi=300)

for name, pipe in trained_models.items():
    probs = pipe.predict_proba(X_test)[:, 1]
    fpr, tpr, _ = roc_curve(y_test, probs)
    auc_val = roc_auc_score(y_test, probs)
    lw = 2.5 if name == best_name else 1.5
    axes[0].plot(fpr, tpr, lw=lw, label=f"{name} (AUC = {auc_val:.3f})")

axes[0].plot([0, 1], [0, 1], "k--", alpha=0.5)
axes[0].set_title("ROC Curve — Held-Out Patients (20%)", fontweight="bold")
axes[0].set_xlabel("False Positive Rate (1 - Specificity)")
axes[0].set_ylabel("True Positive Rate (Sensitivity)")
axes[0].legend(loc="lower right", fontsize=8.5)
axes[0].grid(True, linestyle=":", alpha=0.5)

cm = np.array(results[best_name]["confusion_matrix"])
im = axes[1].imshow(cm, cmap="Blues")
axes[1].set_title(f"Confusion Matrix — {best_name}", fontweight="bold")
axes[1].set_xticks([0, 1])
axes[1].set_yticks([0, 1])
axes[1].set_xticklabels(["Pred Normal", "Pred Tumor"])
axes[1].set_yticklabels(["Actual Normal", "Actual Tumor"])
for i in range(2):
    for j in range(2):
        axes[1].text(j, i, str(cm[i, j]), ha="center", va="center",
                     color="white" if cm[i, j] > cm.max() / 2 else "black",
                     fontsize=14, fontweight="bold")

plt.tight_layout()
plt.savefig("ml_app/artifacts/01_model_validation.png", dpi=300)
plt.close()

plt.figure(figsize=(8.5, 5.8), dpi=300)
shap.plots.beeswarm(shap_exp_test, max_display=13, show=False)
plt.title(f"Global SHAP Feature Impact — {best_name} (Held-Out Test Set)", fontweight="bold")
plt.tight_layout()
plt.savefig("ml_app/artifacts/02_shap_global_summary.png", dpi=300, bbox_inches="tight")
plt.close()

joblib.dump(best_pipe, "ml_app/artifacts/best_model.joblib")
X_train.to_csv("ml_app/artifacts/X_train_background.csv", index=False)

df_test_export = df.iloc[test_idx][["sample_id", "patient_id", "condition"] + FEATURES]
df_test_export.to_csv("ml_app/artifacts/test_samples_demo.csv", index=False)
shap_rank.to_csv("ml_app/artifacts/shap_ranking.csv", index=False)

feature_stats = {}
for g in FEATURES:
    feature_stats[g] = {
        "source": "GSE44076 Hub" if g in HUB_GENES else "Paper Ref (A. alba)",
        "min": round(float(df[g].min()), 3),
        "max": round(float(df[g].max()), 3),
        "median": round(float(df[g].median()), 3),
        "normal_mean": round(float(df.loc[df["label"] == 0, g].mean()), 3),
        "tumor_mean": round(float(df.loc[df["label"] == 1, g].mean()), 3),
    }

metadata = {
    "best_model": best_name,
    "split_mode": split_mode,
    "features": FEATURES,
    "hub_genes": HUB_GENES,
    "ref_genes": REF_GENES,
    "n_train": int(len(X_train)),
    "n_test": int(len(X_test)),
    "n_patients_total": int(n_patients),
    "model_comparison": results,
    "healthy_mucosa_validation": healthy_summary,
    "feature_stats": feature_stats,
    "shap_ranking": shap_rank.to_dict(orient="records"),
}

with open("ml_app/artifacts/metadata.json", "w") as f:
    json.dump(metadata, f, indent=2)

print("Semua artefak berhasil disimpan di ml_app/artifacts/!")

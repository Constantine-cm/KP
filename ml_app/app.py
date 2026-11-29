import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import shap
import streamlit as st

st.set_page_config(
    page_title="CRC Molecular Risk Predictor (GSE44076 + SHAP)",
    page_icon="🧬",
    layout="wide",
)

ARTIFACTS_DIR = Path(__file__).parent / "artifacts"
DATA_DIR = Path(__file__).parent / "data"


@st.cache_resource
def load_model_and_explainer():
    model = joblib.load(ARTIFACTS_DIR / "best_model.joblib")
    X_bg = pd.read_csv(ARTIFACTS_DIR / "X_train_background.csv")
    clf = model.named_steps["clf"]
    scaler = model.named_steps["scaler"]
    is_tree = hasattr(clf, "estimators_") or clf.__class__.__name__.startswith("XGB")
    if is_tree:
        explainer = shap.TreeExplainer(clf)
    else:
        masker = shap.maskers.Independent(X_bg, max_samples=100)
        explainer = shap.explainers.Permutation(
            lambda arr: model.predict_proba(pd.DataFrame(arr, columns=X_bg.columns))[:, 1],
            masker,
            seed=42,
        )
    return model, scaler, explainer, is_tree


@st.cache_data
def load_metadata_and_demo():
    with open(ARTIFACTS_DIR / "metadata.json") as f:
        meta = json.load(f)
    df_demo = pd.read_csv(ARTIFACTS_DIR / "test_samples_demo.csv")
    df_shap = pd.read_csv(ARTIFACTS_DIR / "shap_ranking.csv")
    return meta, df_demo, df_shap


def compute_single_shap(model, scaler, explainer, is_tree, sample_df, features):
    if is_tree:
        X_scaled = scaler.transform(sample_df[features])
        raw_exp = explainer(X_scaled)
        if raw_exp.values.ndim == 3:
            vals = raw_exp.values[0, :, 1]
            base = float(raw_exp.base_values[0, 1])
        else:
            vals = raw_exp.values[0]
            base = float(np.atleast_1d(raw_exp.base_values)[0])
        return shap.Explanation(
            values=vals,
            base_values=base,
            data=sample_df[features].iloc[0].values,
            feature_names=features,
        )
    exp = explainer(sample_df[features], max_evals=150)
    return exp[0]


model, scaler, explainer, is_tree = load_model_and_explainer()
meta, df_demo, df_shap = load_metadata_and_demo()
FEATURES = meta["features"]
HUB_GENES = meta["hub_genes"]
REF_GENES = meta["ref_genes"]
STATS = meta["feature_stats"]

# Inisialisasi nilai slider di session_state
for g in FEATURES:
    key = f"gene_{g}"
    if key not in st.session_state:
        st.session_state[key] = float(STATS[g]["normal_mean"])


def apply_preset(values_dict):
    for g in FEATURES:
        st.session_state[f"gene_{g}"] = float(values_dict[g])


# --- HEADER ---
st.title("🧬 Colorectal Cancer Molecular Risk Predictor")
st.caption(
    f"Model aktif: **{meta['best_model']}** | Panel 13 Gen (10 Hub Genes GSE44076 + 3 Target Paper Referensi) "
    f"| Validasi: **{meta['split_mode']}**"
)
st.info(
    "**Disclaimer Riset:** Aplikasi ini adalah purwarupa *decision-support* & *Explainable AI* berbasis data ekspresi mRNA "
    "jaringan kolon (`GSE44076`, GPL13667) untuk keperluan penelitian bioinformatika, bukan alat diagnosis klinis mandiri."
)

tab1, tab2, tab3 = st.tabs([
    "🔬 Prediksi Pasien & SHAP",
    "📂 Prediksi Massal (Batch CSV)",
    "📊 Validasi Model & Global SHAP",
])

# =====================================================================
# TAB 1: PREDIKSI TUNGGAL + SHAP WATERFALL
# =====================================================================
with tab1:
    st.subheader("Simulasi Profil Ekspresi Gen (Skala log2)")

    c_p1, c_p2, c_p3 = st.columns([1.1, 1.1, 2.2])
    with c_p1:
        st.button(
            "🟢 Muat Rata-Rata Normal",
            use_container_width=True,
            on_click=apply_preset,
            args=({g: STATS[g]["normal_mean"] for g in FEATURES},),
        )
    with c_p2:
        st.button(
            "🔴 Muat Rata-Rata Tumor",
            use_container_width=True,
            on_click=apply_preset,
            args=({g: STATS[g]["tumor_mean"] for g in FEATURES},),
        )
    with c_p3:
        demo_labels = [
            f"{row['sample_id']} ({row['condition']} | {row['patient_id']})"
            for _, row in df_demo.iterrows()
        ]
        selected_demo = st.selectbox(
            "Atau pilih sampel nyata dari 20 pasien uji (Held-Out Test Set):",
            options=range(len(demo_labels)),
            format_func=lambda i: demo_labels[i],
            label_visibility="collapsed",
        )
        sample_row = df_demo.iloc[selected_demo]
        st.button(
            f"📥 Muat Sampel Uji: {sample_row['sample_id']} ({sample_row['condition']})",
            use_container_width=True,
            on_click=apply_preset,
            args=({g: float(sample_row[g]) for g in FEATURES},),
        )

    st.divider()
    col_in, col_out = st.columns([1.05, 1.35], gap="large")

    with col_in:
        st.markdown("**10 Hub Genes Transkriptomik (`GSE44076`)**")
        sub_l, sub_r = st.columns(2)
        for idx, g in enumerate(HUB_GENES):
            target_col = sub_l if idx % 2 == 0 else sub_r
            lo = max(0.0, round(STATS[g]["min"] - 0.5, 2))
            hi = round(STATS[g]["max"] + 0.5, 2)
            with target_col:
                st.slider(g, min_value=lo, max_value=hi, step=0.05, key=f"gene_{g}")

        st.markdown("**3 Target Kinase Paper Referensi (*A. alba*)**")
        ref_cols = st.columns(3)
        for idx, g in enumerate(REF_GENES):
            lo = max(0.0, round(STATS[g]["min"] - 0.5, 2))
            hi = round(STATS[g]["max"] + 0.5, 2)
            with ref_cols[idx]:
                st.slider(g, min_value=lo, max_value=hi, step=0.05, key=f"gene_{g}")

    input_dict = {g: st.session_state[f"gene_{g}"] for g in FEATURES}
    input_df = pd.DataFrame([input_dict])
    risk_prob = float(model.predict_proba(input_df)[0, 1])

    with col_out:
        st.markdown("### Hasil Prediksi Risiko Molekuler")
        if risk_prob >= 0.70:
            risk_label = "RISIKO TINGGI (Profil Tumor CRC)"
            badge_fn = st.error
        elif risk_prob >= 0.40:
            risk_label = "RISIKO MENENGAH / BORDERLINE"
            badge_fn = st.warning
        else:
            risk_label = "RISIKO RENDAH (Profil Jaringan Normal)"
            badge_fn = st.success

        m1, m2 = st.columns(2)
        m1.metric("Probabilitas Tumor CRC", f"{risk_prob * 100:.1f}%")
        m2.metric("Klasifikasi (Threshold 50%)", "Tumor" if risk_prob >= 0.5 else "Normal")
        st.progress(min(max(risk_prob, 0.0), 1.0))
        badge_fn(f"**Interpretasi:** {risk_label}")

        st.markdown("#### Penjelasan Individual (SHAP Waterfall Plot)")
        st.caption("Batang **merah** mendorong probabilitas menuju Tumor; batang **biru** menurunkan risiko menuju Normal.")
        exp_single = compute_single_shap(model, scaler, explainer, is_tree, input_df, FEATURES)
        fig_wf = plt.figure(figsize=(7.5, 5.2))
        shap.plots.waterfall(exp_single, max_display=13, show=False)
        plt.tight_layout()
        st.pyplot(fig_wf, clear_figure=True)

# =====================================================================
# TAB 2: PREDIKSI MASSAL (BATCH CSV)
# =====================================================================
with tab2:
    st.subheader("Prediksi Massal dari File CSV")
    st.write(f"Kolom wajib yang harus ada di file CSV: `{', '.join(FEATURES)}` (skala ekspresi `log2`).")

    b1, b2 = st.columns([2, 1])
    with b1:
        uploaded = st.file_uploader("Unggah file CSV ekspresi gen:", type=["csv"])
    with b2:
        demo_choice = st.radio(
            "Atau uji langsung dataset bawaan:",
            ["Held-Out Test Set (40 sampel)", "Healthy Mucosa Eksternal (50 sampel)"],
        )

    if uploaded is not None:
        df_batch = pd.read_csv(uploaded)
        source_label = uploaded.name
    else:
        if "Healthy" in demo_choice and (DATA_DIR / "GSE44076_healthy_mucosa_13genes.csv").exists():
            df_batch = pd.read_csv(DATA_DIR / "GSE44076_healthy_mucosa_13genes.csv")
            source_label = "GSE44076_healthy_mucosa_13genes.csv"
        else:
            df_batch = df_demo.copy()
            source_label = "test_samples_demo.csv"

    missing_cols = [c for c in FEATURES if c not in df_batch.columns]
    if missing_cols:
        st.error(f"Kolom gen berikut tidak ditemukan pada file CSV: {', '.join(missing_cols)}")
    else:
        probs = model.predict_proba(df_batch[FEATURES])[:, 1]
        preds = np.where(probs >= 0.5, "Tumor", "Normal")
        out_df = df_batch.copy()
        out_df.insert(0, "Predicted_Class", preds)
        out_df.insert(1, "CRC_Risk_Prob (%)", np.round(probs * 100, 2))

        st.markdown(f"**Sumber Data:** `{source_label}` ({len(out_df)} sampel)")
        k1, k2, k3 = st.columns(3)
        k1.metric("Total Sampel", len(out_df))
        k2.metric("Diprediksi Tumor", int((preds == "Tumor").sum()))
        k3.metric("Diprediksi Normal", int((preds == "Normal").sum()))

        st.dataframe(out_df, use_container_width=True, height=360)
        st.download_button(
            "⬇️ Unduh Hasil Prediksi (.csv)",
            data=out_df.to_csv(index=False).encode("utf-8"),
            file_name=f"CRC_predictions_{source_label}",
            mime="text/csv",
        )

# =====================================================================
# TAB 3: VALIDASI MODEL & GLOBAL SHAP
# =====================================================================
with tab3:
    st.subheader("Performa Validasi Model & Transparansi Fitur")

    comp_rows = []
    for m_name, metrics in meta["model_comparison"].items():
        comp_rows.append({
            "Model": f"⭐ {m_name}" if m_name == meta["best_model"] else m_name,
            "5-Fold Group CV AUC": f"{metrics['cv_roc_auc_mean']:.4f} ± {metrics['cv_roc_auc_std']:.4f}",
            "Held-Out Test AUC": round(metrics["test_roc_auc"], 4),
            "Test Accuracy": f"{metrics['test_accuracy'] * 100:.1f}%",
            "Sensitivity": f"{metrics['test_sensitivity'] * 100:.1f}%",
            "Specificity": f"{metrics['test_specificity'] * 100:.1f}%",
            "PR-AUC": round(metrics["test_pr_auc"], 4),
        })
    st.dataframe(pd.DataFrame(comp_rows), use_container_width=True, hide_index=True)

    hm = meta.get("healthy_mucosa_validation", {})
    if hm:
        st.success(
            f"**Uji Spesifisitas Independen (50 Mukosa Kolon Sehat Murni):** "
            f"**{hm['correctly_normal']}/{hm['n_samples']}** benar diprediksi Normal "
            f"(Spesifisitas **{hm['specificity'] * 100:.1f}%**, 0 *False Positive*, "
            f"rata-rata probabilitas risiko **{hm['mean_risk_prob'] * 100:.2f}%**)."
        )

    v1, v2 = st.columns(2)
    with v1:
        st.image(str(ARTIFACTS_DIR / "01_model_validation.png"), caption="Kurva ROC & Confusion Matrix (Held-Out Patients)", use_container_width=True)
    with v2:
        st.image(str(ARTIFACTS_DIR / "02_shap_global_summary.png"), caption="Global SHAP Beeswarm Plot (Dampak Fitur per Sampel)", use_container_width=True)

    st.markdown("#### Peringkat Kontribusi Global SHAP: Hub Genes Transkriptomik vs. Target Kinase")
    st.dataframe(df_shap, use_container_width=True, hide_index=True)

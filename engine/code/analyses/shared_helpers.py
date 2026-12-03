from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# Selected source blocks; executed through RevisionPipeline.
# Block numbers retain source provenance, not execution order across responses.

# %% SOURCE_BLOCK 11
# =============================
# [02] Global paths / names / orders / palettes / feature definitions
# =============================
WORKDIR = Path("/CGM_PROJECT/")

FIGDIR = WORKDIR / "figures_ref_CMC_patient_FIX"
OUTDIR = WORKDIR / "results_ref_CMC_patient_FIX"
NPDIR = OUTDIR / "np_arrays"
DDRTREE_INPUT_DIR = OUTDIR / "ddrtree_inputs"

FIGDIR.mkdir(parents=True, exist_ok=True)
OUTDIR.mkdir(parents=True, exist_ok=True)
NPDIR.mkdir(parents=True, exist_ok=True)
DDRTREE_INPUT_DIR.mkdir(parents=True, exist_ok=True)

REF_PATH = WORKDIR / "0528_kakao_cgm_summary_filtered_REVISED.csv"
PATIENT_PATH = WORKDIR / "0606_heterogenity_full_cohort_gmi_FIX.csv"

# DDRTree output is fixed to the external R/DDRTree result file.
DDRTREE_REF_OUTDIR = Path("/CGM_PROJECT/results_ref_query_pipeline_v2/ddrtree_inputs")
DDRTREE_REF_OUTPUT = DDRTREE_REF_OUTDIR / "ddrtree_output.csv"

REF_NAME = "REF"
PATIENT_NAME = "CMC_patient"
PATIENT_NAME_TOTAL = "CMC_patient_TOTAL"

# -----------------------------
# Core CGM features used for modeling
# -----------------------------
key_metrics = [
    "TIR",  # TIR
    "TITR",
    "TAR", # TAR
    "HBGI",      # HBGI
    "TBR",  # TBR
    "LBGI",      # LBGI
    "CV",    # CV
    "MAGE"       # MAGE
]

extra_cgm_cols = [
    "ADRR", "hourly_auc", "eA1C", "GMI", "MAG"
]

all_cgm_plot_cols = key_metrics
skew_metrics = ["TAR", "HBGI", "TBR", "LBGI", "MAGE"]

cgm_title_map = {
    "TITR": "TITR",
    "TIR": "TIR",
    "TAR": "TAR",
    "TBR": "TBR",
    "CV": "CV",
    "HBGI": "HBGI",
    "LBGI": "LBGI",
    "MAGE": "MAGE",
    "ADRR": "ADRR",
    "hourly_auc": "Hourly AUC",
    "eA1C": "eA1C",
    "GMI": "GMI",
    "MAG": "MAG",
    "skipped": "Skipped"
}

custom_percentile_ranges_cgm = {
    "TITR": (5, 100),
    "TIR": (10, 100),
    "TAR": (5, 95),
    "TBR": (5, 99),
    "CV": (5, 98),
    "HBGI": (5, 95),
    "LBGI": (5, 99),
    "MAGE": (5, 98),
}

# -----------------------------
# FINAL clinical cluster names
# -----------------------------
# Keep the original cluster-to-color assignment fixed.
# Only the plotting/display order is changed below.
_cluster2_color_order = [
    "SE",
    "EHHR",
    "MH",
    "HLV",
    "HHV",
]

cluster2_palette = [CGM_PHENOTYPE_COLORS[g] for g in _cluster2_color_order]
cluster2_color_map = dict(CGM_PHENOTYPE_COLORS)

# FINAL plotting/display order
cluster2_order = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]

# -----------------------------
# Diabetes status / DM type systems
# -----------------------------
# REF  : eA1c-estimated status -> estimated_DM_TYPE
# qobs : observed OGTT-based status -> DM_Type (NGT/preDM/DM)
# Colors are matched between equivalent categories.
_dm_old_palette = {
    "NGT": CGM_CLINICAL_COLORS["NGT"],
    "preDM": CGM_CLINICAL_COLORS["preDM"],
    "DM": CGM_CLINICAL_COLORS["DM"],
}

estimated_dm_type_order = [
    "eA1c < 5.7%",
    "5.7 <= eA1c < 6.5%",
    "eA1c >= 6.5%",
]

estimated_dm_type_palette = {
    "eA1c < 5.7%": _dm_old_palette["NGT"],
    "5.7 <= eA1c < 6.5%": _dm_old_palette["preDM"],
    "eA1c >= 6.5%": _dm_old_palette["DM"],
}

qobs_dm_type_order = ["NGT", "preDM", "DM"]
qobs_dm_type_palette = {
    "NGT": _dm_old_palette["NGT"],
    "preDM": _dm_old_palette["preDM"],
    "DM": _dm_old_palette["DM"],
}

# Explicit aliases for REF eA1c-derived labels.
ref_dm_type_order = estimated_dm_type_order.copy()
ref_dm_type_palette = estimated_dm_type_palette.copy()
ea1c_dm_order = estimated_dm_type_order.copy()
ea1c_dm_palette = estimated_dm_type_palette.copy()

# Legacy aliases default to REF estimated labels only.
# Do NOT use these aliases for qobs/CMC OGTT plots; use qobs_dm_type_order/palette.
dm_type_order = estimated_dm_type_order.copy()
dm_type_palette = estimated_dm_type_palette.copy()
dm_palette = estimated_dm_type_palette.copy()
dm_palette_use = estimated_dm_type_palette.copy()
ea1c_dm_palette = estimated_dm_type_palette.copy()

# Legacy qobs aliases.
dm_palette_qobs_use = qobs_dm_type_palette.copy()

# Mapping used only to normalize legacy REF labels into estimated eA1c labels.
estimated_dm_type_map = {
    1: "eA1c < 5.7%",
    2: "eA1c >= 6.5%",
    3: "5.7 <= eA1c < 6.5%",
    "1": "eA1c < 5.7%",
    "2": "eA1c >= 6.5%",
    "3": "5.7 <= eA1c < 6.5%",
    "NGT": "eA1c < 5.7%",
    "preDM": "5.7 <= eA1c < 6.5%",
    "PreDM": "5.7 <= eA1c < 6.5%",
    "DM": "eA1c >= 6.5%",
    "eA1c < 5.7%": "eA1c < 5.7%",
    "5.7 <= eA1c < 6.5%": "5.7 <= eA1c < 6.5%",
    "eA1c >= 6.5%": "eA1c >= 6.5%",
}

# -----------------------------
# EMR numeric / categorical
# -----------------------------
emr_numeric_candidates = [
    "BMI", "insulin 0", "c-peptide 0", "DM_Duration", "FBS",
    "SysBP", "DiaBP", "TC", "TG", "HDL", "LDL", "BUN", "Cr", "GFR",
    "AST", "ALT", "HbA1c","CGM",
    "Medication_Count", "Insulin", "HOMA_IR", "HOMA_B", "Matsuda", "DI","CPI", "IGI"
]

emr_categorical_candidates = [
    "Sex",  "DM_Type", "Metformin", "Dppiv", "SU", "SGLT2i", "TZD", "Insulin_Code_yes", "Insulin"
]

# Medication count uses the original insulin-use column only once.
medication_cols = ["Metformin", "Dppiv", "SU", "SGLT2i", "TZD", "Insulin_Code_yes"]

custom_scales_emr = {
    "BMI": (20, 30),
    "insulin 0": (3, 12),
    "c-peptide 0": (1, 4),
    "DM_Duration": (0, 20),
    "FBS": (80, 180),
    "SysBP": (100, 160),
    "DiaBP": (50, 100),
    "TC": (100, 260),
    "TG": (50, 300),
    "HDL": (20, 80),
    "LDL": (20, 150),
    "BUN": (5, 25),
    "Cr": (0.5, 1.2),
    "GFR": (40, 120),
    "AST": (10, 80),
    "ALT": (10, 80),
    "HbA1c": (5, 11),

    "Matsuda": (1, 15),
    "DI": (0, 8),
    "Medication_Count": (0, 5),
}

# Sanity check: order and color mapping are intentionally independent.
assert cluster2_order == [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]
assert set(cluster2_order) == set(cluster2_color_map)


# Legacy/loaded cluster labels -> final short labels.
# This keeps old CSV/obs values compatible while displaying only SE/EHH/MH/HHV/HLV.
cluster_abbr_map = {
    "Stable_euglycemic": "SE",
    "Euglycemic_high-hyporisk": "EHHR",
    "Mild_hyperglycemic": "MH",
    "Hyperglycemic_high-variability": "HHV",
    "Hyperglycemic_low-variability": "HLV",
    "Stable euglycemia": "SE",
    "Euglycemia with high hypoglycemia risk": "EHHR",
    "Mild hyperglycemia": "MH",
    "Hyperglycemia with high variability": "HHV",
    "Hyperglycemia with low variability": "HLV",
    "SE": "SE", "EHHR": "EHHR", "MH": "MH", "HHV": "HHV", "HLV": "HLV",
}

def normalize_cluster_abbr(series):
    """Convert legacy clinical-cluster labels to final abbreviations."""
    return series.astype("string").str.strip().replace(cluster_abbr_map)


# -----------------------------
# Shared EMR / beta-cell-function titles
# -----------------------------
title_map_emr = {
    "BMI": "BMI",
    "FBS": "Fasting glucose",
    "SysBP": "Systolic BP",
    "DiaBP": "Diastolic BP",
    "TC": "Total cholesterol",
    "TG": "Triglycerides",
    "AST": "AST",
    "ALT": "ALT",
    "HbA1c": "HbA1c (%)",
    "Medication_Count": "DM medication number",
    "DM_Duration": "DM duration",
    "HOMA_IR": "HOMA-IR",
    "Matsuda": "Matsuda index",
    "HOMA_B": "HOMA-B",
    "IGI": "Insulinogenic index",
    "DI": "Disposition index",
    "CPI": "C-peptide index",
}

# %% SOURCE_BLOCK 13
# =============================
# [03] Common helper functions
# =============================
def detect_id_column(df):
    candidates = ["id", "ID", "Id", "sample_id", "subject_id"]
    for c in candidates:
        if c in df.columns:
            return c
    raise ValueError(f"No ID column found. Available columns: {df.columns.tolist()[:30]}")

def existing_cols(df, cols):
    return [c for c in cols if c in df.columns]

def to_numeric_df(df, cols):
    out = df.copy()
    for c in cols:
        if c in out.columns:
            out[c] = pd.to_numeric(out[c], errors="coerce")
    return out

def basic_qc_table(df, cols, dataset_name="dataset"):
    rows = []
    for c in cols:
        if c not in df.columns:
            rows.append({
                "dataset": dataset_name,
                "feature": c,
                "exists": False,
                "n": 0,
                "missing": np.nan,
                "missing_frac": np.nan,
                "mean": np.nan,
                "std": np.nan,
                "q1": np.nan,
                "median": np.nan,
                "q3": np.nan,
                "min": np.nan,
                "max": np.nan,
            })
            continue

        x = pd.to_numeric(df[c], errors="coerce")
        rows.append({
            "dataset": dataset_name,
            "feature": c,
            "exists": True,
            "n": x.notna().sum(),
            "missing": x.isna().sum(),
            "missing_frac": x.isna().mean(),
            "mean": x.mean(),
            "std": x.std(),
            "q1": x.quantile(0.25),
            "median": x.median(),
            "q3": x.quantile(0.75),
            "min": x.min(),
            "max": x.max(),
        })
    return pd.DataFrame(rows)

def normalize_ref_ea1c_dm_type(df, ea1c_col, out_col="estimated_DM_TYPE"):
    """REF only: classify estimated DM type from eA1c using 5.7/6.5 cutoffs."""
    out = df.copy()
    if ea1c_col not in out.columns:
        raise KeyError(f"{ea1c_col} column not found for REF eA1c-based estimated DM type.")
    out[ea1c_col] = pd.to_numeric(out[ea1c_col], errors="coerce")
    out[out_col] = pd.cut(
        out[ea1c_col],
        bins=[-np.inf, 5.7, 6.5, np.inf],
        right=False,
        labels=estimated_dm_type_order,
        ordered=True,
    )
    # Backward-compatible REF alias for older plotting cells.
    out["DM_Type_from_eA1C"] = out[out_col]
    return out


def normalize_qobs_ogtt_dm_type(df, dm_col="DM_Type", out_col="DM_Type", strict=True):
    """qobs/CMC only: preserve observed OGTT-based DM type as NGT/preDM/DM.

    This function intentionally does NOT translate eA1c labels into NGT/preDM/DM.
    If eA1c labels are present in qobs[dm_col], it raises an error because that would
    mean qobs was already contaminated by REF/eA1c-derived labels.
    """
    out = df.copy()
    if dm_col not in out.columns:
        raise KeyError(f"{dm_col} column not found for OGTT-based qobs DM type.")

    ogtt_map = {
        "1": "NGT",
        "3": "preDM",
        "2": "DM",
        "1.0": "NGT",
        "3.0": "preDM",
        "2.0": "DM",
    }
    forbidden_ea1c_labels = set(estimated_dm_type_order)
    raw = out[dm_col].astype("string").str.strip()

    if strict and raw.isin(forbidden_ea1c_labels).any():
        bad = sorted(raw[raw.isin(forbidden_ea1c_labels)].dropna().unique().tolist())
        raise ValueError(
            "qobs DM_Type contains eA1c-derived labels, but qobs must use observed OGTT labels. "
            f"Found: {bad}. Reload qobs from the original CMC file before running this cell."
        )

    normalized = raw.replace(ogtt_map)
    allowed = set(qobs_dm_type_order)
    unexpected = sorted(normalized.dropna().loc[~normalized.dropna().isin(allowed)].unique().tolist())
    if strict and unexpected:
        raise ValueError(
            "Unexpected qobs OGTT DM_Type labels. Expected NGT/preDM/DM-compatible values. "
            f"Found: {unexpected}"
        )

    out[out_col] = pd.Categorical(normalized, categories=qobs_dm_type_order, ordered=True)
    return out


def add_dm_type_label(df, dm_col="DM_Type"):
    """Legacy REF helper: maps existing REF DM labels to estimated eA1c labels.

    Prefer normalize_ref_ea1c_dm_type(..., out_col='estimated_DM_TYPE') for REF.
    Do not use this on qobs/CMC.
    """
    out = df.copy()
    if dm_col in out.columns:
        out[dm_col] = out[dm_col].map(estimated_dm_type_map).fillna(out[dm_col].astype(str))
        out[dm_col] = pd.Categorical(out[dm_col], categories=estimated_dm_type_order, ordered=True)
    return out

def add_medication_count(df, med_cols=medication_cols, new_col="Medication_Count"):
    meds_exist = [c for c in med_cols if c in df.columns]
    if len(meds_exist) == 0:
        return df
    tmp = df[meds_exist].copy()
    for c in meds_exist:
        tmp[c] = pd.to_numeric(tmp[c], errors="coerce").fillna(0)
        tmp[c] = (tmp[c] > 0).astype(int)
    df[new_col] = tmp.sum(axis=1)
    return df

def preprocess_features(df, features, skewed=None, robust_scale=True):
    if skewed is None:
        skewed = []

    df_model = df.copy()
    df_model = to_numeric_df(df_model, features)

    for f in skewed:
        if f in df_model.columns:
            df_model[f] = np.log1p(df_model[f].clip(lower=0))

    df_model = df_model.dropna(subset=features).copy()

    if robust_scale:
        scaler = RobustScaler()
        X_scaled = scaler.fit_transform(df_model[features])
    else:
        scaler = None
        X_scaled = df_model[features].values

    return df_model, X_scaled, scaler

def transform_query_features(df, features, scaler, skewed=None):
    if skewed is None:
        skewed = []

    out = df.copy()
    out = to_numeric_df(out, features)

    for f in skewed:
        if f in out.columns:
            out[f] = np.log1p(out[f].clip(lower=0))

    out = out.dropna(subset=features).copy()
    X_scaled = scaler.transform(out[features])
    return out, X_scaled

def plot_corr_heatmap(df, features, title, savepath=None):
    corr = df[features].corr()
    plt.figure(figsize=(8, 6))
    sns.heatmap(
        corr,
        cmap="vlag",
        center=0,
        annot=True,
        fmt=".2f",
        square=True,
        linewidths=0.5,
        linecolor="white"
    )
    plt.title(title)
    plt.tight_layout()
    if savepath is not None:
        cgm_savefig(plt.gcf(),savepath, dpi=300, bbox_inches="tight")
        cgm_savefig(plt.gcf(),Path(savepath).with_suffix(".tiff"), dpi=300, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.show()

# %% SOURCE_BLOCK 15
def plot_heatmap_by_cluster_mean(
    df,
    cluster_col,
    features,
    order,
    figdir,
    prefix,
    rename_map=None,
    title="Heatmap",
    add_group_labels=False,
    group_boundaries=None,
    group_labels=None,
    group_centers=None,
    group_colors=None,
    top_margin=0.82,
    cmap="vlag"
):
    features = [f for f in features if f in df.columns]
    if len(features) == 0:
        print(f"[SKIP] No valid features found for {prefix}")
        return
    if cluster_col not in df.columns:
        print(f"[SKIP] Cluster column not found: {cluster_col}")
        return

    sub = df[[cluster_col] + features].copy()
    for f in features:
        sub[f] = pd.to_numeric(sub[f], errors="coerce")
    sub = sub.dropna(subset=[cluster_col]).copy()

    if sub.empty:
        print(f"[SKIP] Data empty after dropping NA cluster for {prefix}")
        return

    heat_df = sub.groupby(cluster_col, observed=False)[features].mean()

    if order is not None:
        heat_df = heat_df.loc[[c for c in order if c in heat_df.index]]

    heat_df = heat_df[[c for c in features if c in heat_df.columns]]

    if heat_df.shape[0] == 0 or heat_df.shape[1] == 0:
        print(f"[SKIP] Heatmap matrix empty for {prefix}")
        return

    if rename_map is not None:
        heat_df = heat_df.rename(columns=rename_map)

    heat_z = (heat_df - heat_df.mean(axis=0)) / heat_df.std(axis=0)
    heat_z = heat_z.replace([np.inf, -np.inf], np.nan)
    heat_z = heat_z.dropna(axis=1, how="all").dropna(axis=0, how="all")

    if heat_z.shape[0] == 0 or heat_z.shape[1] == 0:
        print(f"[SKIP] Heatmap z-score matrix empty/all-NaN for {prefix}")
        return

    fig, ax = plt.subplots(figsize=(9, 6))
    sns.heatmap(
        heat_z,
        cmap=cmap,
        center=0,
        annot=True,
        fmt=".2f",
        annot_kws={"size": 9},
        linewidths=0.5,
        linecolor="white",
        cbar_kws={"label": "Z-score"},
        ax=ax
    )

    ax.set_title(title, fontsize=14, fontweight="bold", pad=35)
    ax.set_xticklabels(ax.get_xticklabels(), fontsize=10, rotation=0)
    ax.set_yticklabels(ax.get_yticklabels(), fontsize=10, rotation=0)

    if add_group_labels:
        if group_boundaries is not None:
            for x in group_boundaries:
                ax.vlines(x, *ax.get_ylim(), colors="black", linewidth=2)

        if (
            group_labels is not None and
            group_centers is not None and
            group_colors is not None
        ):
            for label, center, color in zip(group_labels, group_centers, group_colors):
                ax.text(
                    center,
                    -0.2,
                    label,
                    ha="center",
                    va="center",
                    fontsize=11,
                    fontweight="bold",
                    color=color,
                    transform=ax.transData
                )

    plt.tight_layout()
    plt.subplots_adjust(top=top_margin)
    cgm_savefig(plt.gcf(),Path(figdir) / f"{prefix}.png", dpi=300, bbox_inches="tight")
    cgm_savefig(plt.gcf(),Path(Path(figdir) / f"{prefix}.png").with_suffix(".tiff"), dpi=300, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.show()

def plot_feature_map_on_ddr(
    df, features, x_col, y_col, figdir, prefix,
    cmap="coolwarm", percentile_range=(0, 100),
    custom_percentile_ranges=None, custom_scales=None, title_map=None, ncols=4
):
    if custom_percentile_ranges is None:
        custom_percentile_ranges = {}
    if custom_scales is None:
        custom_scales = {}
    if title_map is None:
        title_map = {}

    features = [f for f in features if f in df.columns]
    if len(features) == 0:
        print(f"[SKIP] No valid features found for {prefix}")
        return

    n = len(features)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3.7 * nrows))
    axes = np.array(axes).reshape(-1)

    for i, feat in enumerate(features):
        ax = axes[i]

        vals = pd.to_numeric(df[feat], errors="coerce")
        x = pd.to_numeric(df[x_col], errors="coerce")
        y = pd.to_numeric(df[y_col], errors="coerce")
        valid = vals.notna() & x.notna() & y.notna()
        vals_valid = vals[valid]

        if len(vals_valid) == 0:
            ax.axis("off")
            continue

        if feat in custom_scales:
            vmin, vmax = custom_scales[feat]
        else:
            pr = custom_percentile_ranges.get(feat, percentile_range)
            vmin, vmax = np.nanpercentile(vals_valid, pr)

        sca = ax.scatter(
            x[valid], y[valid],
            c=vals_valid,
            cmap=cmap,
            s=25,
            alpha=0.9,
            linewidth=0,
            vmin=vmin,
            vmax=vmax
        )
        cbar = plt.colorbar(sca, ax=ax, fraction=0.046, pad=0.04)
        cbar.ax.tick_params(labelsize=9)

        ax.set_title(title_map.get(feat, feat))
        ax.set_xlabel(x_col)
        ax.set_ylabel(y_col)

    for j in range(n, len(axes)):
        fig.delaxes(axes[j])

    plt.tight_layout()
    cgm_savefig(plt.gcf(),Path(figdir) / f"{prefix}.png", dpi=300, bbox_inches="tight")
    cgm_savefig(plt.gcf(),Path(Path(figdir) / f"{prefix}.png").with_suffix(".tiff"), dpi=300, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.show()

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


def plot_boxplot_pseudotime_by_cluster(
    df,
    cluster_col,
    pt_col,
    order,
    palette,
    title,
    figdir,
    prefix,
    figsize=(6, 5),
    rotation=40,
    title_fs=13,
    label_fs=12,
    tick_fs=10,
    dpi=600,
    save_pdf=True,
    save_tiff=True,
    show=True,
):
    figdir = Path(figdir)
    figdir.mkdir(parents=True, exist_ok=True)

    df2 = df[[cluster_col, pt_col]].copy()
    df2[pt_col] = pd.to_numeric(df2[pt_col], errors="coerce")
    df2 = df2.dropna(subset=[cluster_col, pt_col])

    # 실제 존재하는 cluster만 유지
    order_use = [x for x in order if x in df2[cluster_col].astype(str).unique()]
    palette_use = {k: palette[k] for k in order_use if k in palette}

    df2[cluster_col] = pd.Categorical(
        df2[cluster_col].astype(str),
        categories=order_use,
        ordered=True
    )
    df2 = df2.dropna(subset=[cluster_col])

    if df2.empty:
        raise ValueError("No valid data left after filtering cluster/order and pseudotime.")

    fig, ax = plt.subplots(figsize=figsize)

    sns.boxplot(
        data=df2,
        x=cluster_col,
        y=pt_col,
        order=order_use,
        palette=palette_use,
        ax=ax
    )

    ax.set_xticklabels(ax.get_xticklabels(), rotation=rotation, ha="right", fontsize=tick_fs)
    ax.tick_params(axis="y", labelsize=tick_fs)
    ax.set_xlabel(cluster_col, fontsize=label_fs)
    ax.set_ylabel(pt_col, fontsize=label_fs)
    ax.set_title(title, fontsize=title_fs)

    fig.tight_layout()

    saved_files = []

    if save_pdf:
        pdf_path = figdir / f"{prefix}.pdf"
        cgm_savefig(fig,
            pdf_path,
            bbox_inches="tight",
            facecolor="white",
            transparent=False
        )
        saved_files.append(pdf_path)

    if save_tiff:
        tiff_path = figdir / f"{prefix}.tiff"
        cgm_savefig(fig,
            tiff_path,
            dpi=dpi,
            bbox_inches="tight",
            facecolor="white",
            transparent=False,
            pil_kwargs={"compression": "tiff_lzw"}
        )
        saved_files.append(tiff_path)

    for p in saved_files:
        if not p.exists() or p.stat().st_size == 0:
            raise IOError(f"Save failed or empty file: {p}")
        print(f"[SAVED] {p} ({p.stat().st_size/1024/1024:.2f} MB)")

    if show:
        plt.show()
    else:
        plt.close(fig)

    return fig, ax

def plot_vs_pseudotime(
    df, pt_col, features, figdir, prefix,
    ncols=4, figsize=None, title_prefix="",
    scatter_size=12, scatter_alpha=0.35,
    line_color="red", title_fs=11, label_fs=10, tick_fs=9,
    add_stats=True,
    trim_percentile=None,
    dpi=600
):
    features = [f for f in features if f in df.columns]

    if len(features) == 0:
        print(f"[SKIP] No valid features found for {prefix}")
        return pd.DataFrame()

    n = len(features)
    nrows = int(np.ceil(n / ncols))

    if figsize is None:
        figsize = (3.8 * ncols, 3.4 * nrows)

    fig, axes = plt.subplots(nrows, ncols, figsize=figsize, squeeze=False)
    axes = axes.flatten()

    stat_rows = []

    for i, feat in enumerate(features):
        ax = axes[i]

        sub = df[[pt_col, feat]].copy()
        sub[feat] = pd.to_numeric(sub[feat], errors="coerce")
        sub[pt_col] = pd.to_numeric(sub[pt_col], errors="coerce")
        sub = sub.dropna()

        if len(sub) < 3:
            ax.axis("off")
            continue

        stat_sub = sub.copy()

        if trim_percentile is not None:
            lo, hi = np.nanpercentile(
                sub[feat],
                [trim_percentile, 100 - trim_percentile]
            )
            sub = sub[(sub[feat] >= lo) & (sub[feat] <= hi)].copy()

        sns.regplot(
            data=sub,
            x=pt_col,
            y=feat,
            scatter_kws={
                "s": scatter_size,
                "alpha": scatter_alpha,
                "color": "black",
                "rasterized": True
            },
            line_kws={"color": line_color, "lw": 2},
            lowess=True,
            ax=ax
        )

        if add_stats:
            r, p = spearmanr(stat_sub[pt_col], stat_sub[feat], nan_policy="omit")

            stat_rows.append({
                "feature": feat,
                "n": len(stat_sub),
                "spearman_r": r,
                "p_value": p,
            })

            ax.text(
                0.04,
                0.96,
                f"Spearman r={r:.2f}\n{format_pvalue(p)}",
                transform=ax.transAxes,
                ha="left",
                va="top",
                fontsize=8,
                bbox=dict(
                    boxstyle="round,pad=0.25",
                    fc="white",
                    ec="0.8",
                    alpha=0.85
                )
            )

        ax.set_title(f"{title_prefix}{feat}", fontsize=title_fs, pad=10)
        ax.set_ylabel(feat, fontsize=label_fs)
        ax.tick_params(axis="both", labelsize=tick_fs)

        row_idx = i // ncols
        is_bottom_row = row_idx == nrows - 1

        if is_bottom_row:
            ax.set_xlabel(pt_col, fontsize=label_fs)
        else:
            ax.set_xlabel("")
            ax.tick_params(axis="x", labelbottom=False)

    for j in range(n, len(axes)):
        axes[j].axis("off")

    plt.tight_layout(h_pad=2.0, w_pad=1.0)
    save_show(fig, figdir=figdir, prefix=prefix, dpi=dpi, save_pdf=True)

    stat_df = pd.DataFrame(stat_rows)

    if not stat_df.empty:
        stat_df["p_adj"] = multipletests(stat_df["p_value"], method="fdr_bh")[1]
        stat_df.to_csv(Path(figdir) / f"{prefix}_statistics.csv", index=False)

    return stat_df

# %% SOURCE_BLOCK 16
def plot_cluster_along_pseudotime(
    df, pt_col, cluster_col, order, palette, figdir, prefix,
    q=6, title_prefix="", bar_figsize=(8, 4.5), area_figsize=(8, 5),
    title_fs=13, label_fs=11, tick_fs=10, rotation=90, dpi=600
):
    """Plot cluster composition across pseudotime quantile bins.

    X-axis labels are explicitly forced to ``rotation`` after plotting and
    again after tight_layout so pandas/matplotlib cannot reset them.
    Figures use the explicit shared cgm_savefig exporter.
    """
    required = [pt_col, cluster_col]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise KeyError(f"Missing columns: {missing}")
    if order is None or len(order) == 0:
        raise ValueError("order is empty; define the plotting order before calling this function.")
    if not isinstance(palette, dict):
        raise TypeError("palette must be a dictionary keyed by group label.")
    missing_colors = [g for g in order if g not in palette]
    if missing_colors:
        raise ValueError(f"Palette is missing keys: {missing_colors}")

    df2 = df[[pt_col, cluster_col]].copy()
    df2[pt_col] = pd.to_numeric(df2[pt_col], errors="coerce")
    df2 = df2.dropna(subset=[pt_col, cluster_col]).copy()
    df2[cluster_col] = df2[cluster_col].astype(str)
    df2 = df2[df2[cluster_col].isin(order)].copy()

    if len(df2) == 0:
        print(f"[SKIP] No valid data for {prefix}")
        return None

    df2[cluster_col] = pd.Categorical(df2[cluster_col], categories=order, ordered=True)
    df2["pt_bin"] = pd.qcut(df2[pt_col], q=q, duplicates="drop")

    pt_cluster_counts = pd.crosstab(df2["pt_bin"], df2[cluster_col], dropna=False)
    pt_cluster_counts = pt_cluster_counts.reindex(columns=order, fill_value=0)
    totals = pt_cluster_counts.sum(axis=1).replace(0, np.nan)
    pt_cluster_prop = pt_cluster_counts.div(totals, axis=0).fillna(0)

    pt_bin_center = df2.groupby("pt_bin", observed=False)[pt_col].mean()
    pt_cluster_prop = pt_cluster_prop.loc[pt_bin_center.index]
    x_values = pt_bin_center.to_numpy(dtype=float)
    labels = [f"{x:.2f}" for x in x_values]
    colors = [palette[c] for c in order]

    def _force_rotation(ax):
        ax.tick_params(axis="x", labelrotation=rotation, labelsize=tick_fs)
        for label in ax.get_xticklabels():
            label.set_rotation(rotation)
            label.set_rotation_mode("anchor")
            label.set_ha("center" if rotation in (0, 90) else "right")
            label.set_va("top")
        ax.figure.canvas.draw()

    fig, ax = plt.subplots(figsize=bar_figsize)
    bar_df = pt_cluster_prop.copy()
    bar_df.index = labels
    bar_df.plot(
        kind="bar", stacked=True, color=colors, ax=ax, width=0.85,
        edgecolor="black", linewidth=0.6, rot=rotation,
    )
    ax.set_xlabel(f"Mean {pt_col} per bin", fontsize=label_fs)
    ax.set_ylabel("Proportion", fontsize=label_fs)
    ax.set_title(f"{title_prefix} composition along {pt_col}".strip(), fontsize=title_fs)
    ax.set_ylim(0, 1)
    ax.legend(title=cluster_col, bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    ax.tick_params(axis="y", labelsize=tick_fs)
    _force_rotation(ax)
    fig.tight_layout()
    _force_rotation(ax)
    cgm_savefig(fig,Path(figdir) / f"{prefix}_stacked_bar.pdf", dpi=dpi, bbox_inches="tight")
    plt.show()
    plt.close(fig)

    fig, ax = plt.subplots(figsize=area_figsize)
    ax.stackplot(
        x_values,
        *[pt_cluster_prop[c].to_numpy(dtype=float) for c in order],
        labels=order,
        colors=colors,
    )
    ax.set_xlabel(pt_col, fontsize=label_fs)
    ax.set_ylabel("Proportion", fontsize=label_fs)
    ax.set_title(f"{title_prefix} dynamics along {pt_col}".strip(), fontsize=title_fs)
    ax.set_ylim(0, 1)
    ax.set_xticks(x_values)
    ax.set_xticklabels(labels)
    ax.legend(title=cluster_col, bbox_to_anchor=(1.05, 1), loc="upper left", frameon=False)
    ax.tick_params(axis="y", labelsize=tick_fs)
    _force_rotation(ax)
    fig.tight_layout()
    _force_rotation(ax)
    cgm_savefig(fig,Path(figdir) / f"{prefix}_area.pdf", dpi=dpi, bbox_inches="tight")
    plt.show()
    plt.close(fig)

    return {
        "counts": pt_cluster_counts,
        "proportions": pt_cluster_prop,
        "bin_centers": pt_bin_center,
    }

def fit_mapping_function(ref_obs, features, x_col="DDR_dim1", y_col="DDR_dim2", skewed=None):
    if skewed is None:
        skewed = []

    df = ref_obs[features + [x_col, y_col]].copy()
    df = to_numeric_df(df, features + [x_col, y_col]).dropna()

    df_proc, X_ref, scaler = preprocess_features(
        df,
        features=features,
        skewed=skewed,
        robust_scale=True
    )

    y_dim1 = df_proc[x_col].values
    y_dim2 = df_proc[y_col].values

    terms = s(0)
    for i in range(1, len(features)):
        terms = terms + s(i)

    gam_dim1 = LinearGAM(terms).fit(X_ref, y_dim1)
    gam_dim2 = LinearGAM(terms).fit(X_ref, y_dim2)

    pred_dim1_ref = gam_dim1.predict(X_ref)
    pred_dim2_ref = gam_dim2.predict(X_ref)

    print("[Reference fit performance]")
    print("Dim1")
    print(" Pearson r:", pearsonr(y_dim1, pred_dim1_ref)[0])
    print(" R2 :", r2_score(y_dim1, pred_dim1_ref))
    print(" RMSE :", mean_squared_error(y_dim1, pred_dim1_ref, squared=False))
    print("Dim2")
    print(" Pearson r:", pearsonr(y_dim2, pred_dim2_ref)[0])
    print(" R2 :", r2_score(y_dim2, pred_dim2_ref))
    print(" RMSE :", mean_squared_error(y_dim2, pred_dim2_ref, squared=False))

    return {
        "df_ref_model": df_proc,
        "scaler": scaler,
        "gam_dim1": gam_dim1,
        "gam_dim2": gam_dim2,
    }

def map_query_to_ref(query_obs, model_dict, features, ref_obs_for_labels, skewed=None):
    if skewed is None:
        skewed = []

    q_df = query_obs[features].copy()
    q_df = to_numeric_df(q_df, features).dropna()

    q_df_proc = q_df.copy()
    for f in skewed:
        if f in q_df_proc.columns:
            q_df_proc[f] = np.log1p(q_df_proc[f].clip(lower=0))

    X_q = model_dict["scaler"].transform(q_df_proc[features])

    q_df_proc["pred_dim1"] = model_dict["gam_dim1"].predict(X_q)
    q_df_proc["pred_dim2"] = model_dict["gam_dim2"].predict(X_q)

    ref_coords = model_dict["df_ref_model"][["DDR_dim1", "DDR_dim2"]].values
    nn = NearestNeighbors(n_neighbors=1, metric="euclidean")
    nn.fit(ref_coords)

    pred_coords = q_df_proc[["pred_dim1", "pred_dim2"]].values
    dist, idx = nn.kneighbors(pred_coords)

    q_df_proc["dist_to_ref"] = dist.flatten()
    q_df_proc["nearest_ref_idx_pos"] = idx.flatten()
    q_df_proc["snap_dim1"] = ref_coords[idx.flatten(), 0]
    q_df_proc["snap_dim2"] = ref_coords[idx.flatten(), 1]

    ref_meta = model_dict["df_ref_model"].copy()
    for col in ["State", "Pseudotime", "clinical_cluster"]:
        if col in ref_obs_for_labels.columns:
            ref_meta[col] = ref_obs_for_labels.loc[ref_meta.index, col].values

    if "State" in ref_meta.columns:
        q_df_proc["mapped_State"] = ref_meta.iloc[idx.flatten()]["State"].values
    if "Pseudotime" in ref_meta.columns:
        q_df_proc["mapped_Pseudotime"] = ref_meta.iloc[idx.flatten()]["Pseudotime"].values
    if "clinical_cluster" in ref_meta.columns:
        q_df_proc["mapped_clinical_cluster"] = ref_meta.iloc[idx.flatten()]["clinical_cluster"].values

    return q_df_proc

def join_mapping_results(adata_obj, result_df):
    overlap = [c for c in result_df.columns if c in adata_obj.obs.columns]
    if overlap:
        adata_obj.obs = adata_obj.obs.drop(columns=overlap)
    adata_obj.obs = adata_obj.obs.join(result_df, how="left")

def add_ref_plot_columns(adata_obj):
    if "clinical_cluster" in adata_obj.obs.columns:
        adata_obj.obs["plot_cluster2"] = adata_obj.obs["clinical_cluster"].astype(str)
    if "State" in adata_obj.obs.columns:
        adata_obj.obs["plot_state"] = adata_obj.obs["State"].astype(str)
    if "Pseudotime" in adata_obj.obs.columns:
        adata_obj.obs["plot_pseudotime"] = pd.to_numeric(adata_obj.obs["Pseudotime"], errors="coerce")

def add_query_plot_columns(adata_obj):
    if "mapped_clinical_cluster" in adata_obj.obs.columns:
        adata_obj.obs["plot_cluster2"] = adata_obj.obs["mapped_clinical_cluster"].astype(str)
    if "mapped_State" in adata_obj.obs.columns:
        adata_obj.obs["plot_state"] = adata_obj.obs["mapped_State"].astype(str)
    if "mapped_Pseudotime" in adata_obj.obs.columns:
        adata_obj.obs["plot_pseudotime"] = pd.to_numeric(adata_obj.obs["mapped_Pseudotime"], errors="coerce")

def plot_n_separate_bars(adatas, names, col, normalize=True, figsize=None, rotation=90, order=None):
    n = len(adatas)
    if figsize is None:
        figsize = (5 * n, 4)

    fig, axes = plt.subplots(1, n, figsize=figsize, sharey=True)
    if n == 1:
        axes = [axes]

    if order is not None:
        all_cats = list(order)
    else:
        all_cats = set()
        for ad in adatas:
            vals = ad.obs[col].dropna().astype(str).unique().tolist()
            all_cats.update(vals)
        all_cats = sorted(all_cats)

    for ax, ad, name in zip(axes, adatas, names):
        s = ad.obs[col].dropna().astype(str)
        if normalize:
            vc = s.value_counts(normalize=True).reindex(all_cats, fill_value=0)
            ylabel = "Proportion"
        else:
            vc = s.value_counts().reindex(all_cats, fill_value=0)
            ylabel = "Count"

        ax.bar(vc.index, vc.values, edgecolor="black", linewidth=0.6)
        ax.set_title(name)
        ax.set_ylabel(ylabel)
        ax.tick_params(axis="x", rotation=rotation)

    plt.tight_layout()
    plt.show()

def plot_n_separate_hist(adatas, names, col, bins=30, figsize=None):
    n = len(adatas)
    if figsize is None:
        figsize = (5 * n, 4)

    fig, axes = plt.subplots(1, n, figsize=figsize, sharey=True)
    if n == 1:
        axes = [axes]

    for ax, ad, name in zip(axes, adatas, names):
        x = pd.to_numeric(ad.obs[col], errors="coerce").dropna()
        ax.hist(x, bins=bins)
        ax.set_title(name)
        ax.set_xlabel(col)
        ax.set_ylabel("Count")

    plt.tight_layout()
    plt.show()



def plot_query_features_on_ref(
    ref_df,
    query_df,
    features,
    x_ref="DDR_dim1",
    y_ref="DDR_dim2",
    x_query="snap_dim1",
    y_query="snap_dim2",
    figdir=None,
    prefix="query_on_ref",
    cmap="coolwarm",
    percentile_range=(5, 95),
    custom_percentile_ranges=None,
    custom_scales=None,
    title_map=None,
    bg_color="lightgray",
    bg_alpha=0.25,
    bg_size=10,
    fg_size=28,
    fg_alpha=0.95,
    ncols=4,
    figsize=(16, 7),
):
    if custom_percentile_ranges is None:
        custom_percentile_ranges = {}
    if custom_scales is None:
        custom_scales = {}
    if title_map is None:
        title_map = {}

    features = [f for f in features if f in query_df.columns]
    if len(features) == 0:
        print(f"[SKIP] No valid features found for {prefix}")
        return

    n_features = len(features)
    nrows = int(np.ceil(n_features / ncols))

    if figsize is None:
        figsize = (4.8 * ncols, 4.5 * nrows)

    fig, axes = plt.subplots(nrows, ncols, figsize=figsize)
    axes = np.array(axes).reshape(-1)

    for i, feat in enumerate(features):
        ax = axes[i]

        ax.scatter(
            ref_df[x_ref],
            ref_df[y_ref],
            s=bg_size,
            alpha=bg_alpha,
            color=bg_color,
            linewidth=0,
            rasterized=True
        )

        vals = pd.to_numeric(query_df[feat], errors="coerce")
        x = pd.to_numeric(query_df[x_query], errors="coerce")
        y = pd.to_numeric(query_df[y_query], errors="coerce")
        valid = vals.notna() & x.notna() & y.notna()
        vals_valid = vals[valid]

        if len(vals_valid) == 0:
            ax.set_title(title_map.get(feat, feat))
            ax.axis("off")
            continue

        if feat in custom_scales:
            vmin, vmax = custom_scales[feat]
        else:
            pr = custom_percentile_ranges.get(feat, percentile_range)
            vmin, vmax = np.nanpercentile(vals_valid, pr)

        sca = ax.scatter(
            x[valid],
            y[valid],
            c=vals_valid,
            cmap=cmap,
            s=fg_size,
            alpha=fg_alpha,
            linewidth=0,
            vmin=vmin,
            vmax=vmax,
            rasterized=True
        )

        cbar = plt.colorbar(sca, ax=ax, fraction=0.046, pad=0.04)
        cbar.ax.tick_params(labelsize=9)

        ax.set_title(title_map.get(feat, feat), fontsize=11)
        ax.set_xlabel(x_ref)
        ax.set_ylabel(y_ref)

    for j in range(n_features, len(axes)):
        fig.delaxes(axes[j])

    plt.tight_layout()

    if figdir is not None:
        cgm_savefig(plt.gcf(),Path(figdir) / f"{prefix}.png", dpi=300, bbox_inches="tight")
        cgm_savefig(plt.gcf(),Path(Path(figdir) / f"{prefix}.png").with_suffix(".tiff"), dpi=300, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})

    plt.show()

# %% SOURCE_BLOCK 17
def plot_query_mixed_on_ref_grid(
    ref_df,
    query_df,
    features,
    query_name,
    figdir=None,
    prefix="mixed_on_ref",
    ncols=4,
    x_ref="DDR_dim1",
    y_ref="DDR_dim2",
    x_query="snap_dim1",
    y_query="snap_dim2",
    numeric_features=None,
    categorical_features=None,
    cmap="coolwarm",
    percentile_range=(5, 95),
    panel_w=4.8,
    panel_h=4.4,
    bg_color="lightgray",
    bg_alpha=0.22,
    bg_size=8,
    fg_size=30,
    dpi=600,
):
    if numeric_features is None:
        numeric_features = []
    if categorical_features is None:
        categorical_features = []

    features = [f for f in features if f in query_df.columns]
    n = len(features)
    nrows = int(np.ceil(n / ncols))

    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(panel_w * ncols, panel_h * nrows),
        squeeze=False
    )
    axes = axes.flatten()

    for i, feat in enumerate(features):
        ax = axes[i]

        ax.scatter(
            ref_df[x_ref], ref_df[y_ref],
            color=bg_color, alpha=bg_alpha,
            s=bg_size, linewidth=0, rasterized=True
        )

        plot_df = query_df[[x_query, y_query, feat]].copy()
        plot_df[x_query] = pd.to_numeric(plot_df[x_query], errors="coerce")
        plot_df[y_query] = pd.to_numeric(plot_df[y_query], errors="coerce")
        plot_df = plot_df.dropna(subset=[x_query, y_query, feat])

        if plot_df.empty:
            ax.axis("off")
            continue

        is_numeric = (
            feat in numeric_features or
            pd.api.types.is_numeric_dtype(query_df[feat])
        ) and feat not in categorical_features

        if is_numeric:
            vals = pd.to_numeric(plot_df[feat], errors="coerce")
            valid = vals.notna()
            vals = vals[valid]
            sub = plot_df.loc[valid].copy()

            vmin, vmax = np.nanpercentile(vals, percentile_range)

            sca = ax.scatter(
                sub[x_query], sub[y_query],
                c=vals,
                cmap=cmap,
                s=fg_size,
                alpha=0.95,
                linewidth=0,
                vmin=vmin,
                vmax=vmax,
                rasterized=True
            )

            cbar = plt.colorbar(sca, ax=ax, fraction=0.045, pad=0.03)
            cbar.ax.tick_params(labelsize=7)

        else:
            plot_df[feat] = plot_df[feat].astype(str)

            if feat in ["estimated_DM_TYPE", "DM_Type_from_eA1C"]:
                pal = estimated_dm_type_palette
            elif feat in ["DM_Type", "OGTT_DM_Type"]:
                pal = qobs_dm_type_palette
            else:
                cats = sorted(plot_df[feat].unique().tolist())
                pal = dict(zip(cats, sns.color_palette("Set2", n_colors=len(cats))))

            sns.scatterplot(
                data=plot_df,
                x=x_query,
                y=y_query,
                hue=feat,
                palette=pal,
                s=fg_size,
                alpha=0.9,
                edgecolor="black",
                linewidth=0.2,
                ax=ax,
                legend=True
            )

            ax.legend(
                title=feat,
                loc="upper right",
                fontsize=6.5,
                title_fontsize=7,
                frameon=True,
                markerscale=0.65
            )

        ax.set_title(feat, fontsize=10, pad=8)
        ax.set_xlabel("Reference DDRTree Dim1")
        ax.set_ylabel("Reference DDRTree Dim2")

        row_idx = i // ncols
        if row_idx < nrows - 1:
            ax.set_xlabel("")
            ax.tick_params(axis="x", labelbottom=False)

    for j in range(n, len(axes)):
        axes[j].axis("off")

    fig.suptitle(
        f"{query_name}: clinical variables on reference DDRTree",
        fontsize=13,
        y=0.995
    )

    plt.tight_layout(rect=[0, 0, 1, 0.965], h_pad=2.0, w_pad=1.0)

    if figdir is not None:
        cgm_savefig(fig,Path(figdir) / f"{query_name}_{prefix}.png", dpi=dpi, bbox_inches="tight")
        cgm_savefig(fig,Path(Path(figdir) / f"{query_name}_{prefix}.png").with_suffix(".tiff"), dpi=dpi, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
        cgm_savefig(fig,Path(figdir) / f"{query_name}_{prefix}.pdf", dpi=dpi, bbox_inches="tight")
        cgm_savefig(fig,Path(Path(figdir) / f"{query_name}_{prefix}.pdf").with_suffix(".tiff"), dpi=dpi, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})

    plt.show()

def plot_query_numeric_on_ref_grid(
    ref_df,
    query_df,
    features,
    figdir=None,
    prefix="query_numeric_on_ref",
    x_ref="DDR_dim1",
    y_ref="DDR_dim2",
    x_query="snap_dim1",
    y_query="snap_dim2",
    cmap="coolwarm",
    custom_scales=None,
    percentile_range=(5, 95),
    title_map=None,
    ncols=4,
    row_height=3.5,
    bg_color="lightgray",
    bg_alpha=0.25,
    bg_size=10,
    fg_size=28,
    fg_alpha=0.95,
):
    if custom_scales is None:
        custom_scales = {}
    if title_map is None:
        title_map = {}

    features = [f for f in features if f in query_df.columns]
    if len(features) == 0:
        print(f"[SKIP] No valid features found for {prefix}")
        return

    n = len(features)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, row_height * nrows))
    axes = np.array(axes).reshape(-1)

    for i, feat in enumerate(features):
        ax = axes[i]

        ax.scatter(
            ref_df[x_ref],
            ref_df[y_ref],
            color=bg_color,
            alpha=bg_alpha,
            s=bg_size,
            linewidth=0
        )

        vals = pd.to_numeric(query_df[feat], errors="coerce")
        x = pd.to_numeric(query_df[x_query], errors="coerce")
        y = pd.to_numeric(query_df[y_query], errors="coerce")
        valid = vals.notna() & x.notna() & y.notna()
        vals_valid = vals[valid]

        if len(vals_valid) == 0:
            ax.set_title(title_map.get(feat, feat))
            ax.axis("off")
            continue

        if feat in custom_scales:
            vmin, vmax = custom_scales[feat]
        else:
            vmin, vmax = np.nanpercentile(vals_valid, percentile_range)

        sca = ax.scatter(
            x[valid], y[valid],
            c=vals_valid,
            cmap=cmap,
            s=fg_size,
            alpha=fg_alpha,
            linewidth=0,
            vmin=vmin,
            vmax=vmax
        )

        cbar = plt.colorbar(sca, ax=ax, fraction=0.046, pad=0.04)
        cbar.ax.tick_params(labelsize=8)

        ax.set_title(title_map.get(feat, feat))
        ax.set_xlabel("Reference DDRTree Dim1")
        ax.set_ylabel("Reference DDRTree Dim2")

    for j in range(n, len(axes)):
        axes[j].axis("off")

    plt.tight_layout()

    if figdir is not None:
        cgm_savefig(plt.gcf(),Path(figdir) / f"{prefix}.png", dpi=300, bbox_inches="tight")
        cgm_savefig(plt.gcf(),Path(Path(figdir) / f"{prefix}.png").with_suffix(".tiff"), dpi=300, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})

    plt.show()

def plot_query_feature_on_ref_singlepanel(
    ref_df,
    query_df,
    feature,
    x_ref="DDR_dim1",
    y_ref="DDR_dim2",
    x_query="snap_dim1",
    y_query="snap_dim2",
    title=None,
    cmap="viridis",
    percentile_range=(5, 95),
    custom_scale=None,
    width=6,
    height=5,
    bg_color="lightgray",
    bg_alpha=0.25,
    bg_size=10,
    fg_size=30,
    fg_alpha=0.95,
    edgecolor="black",
    edgewidth=0.3,
    cbar_label=None,
    savepath=None,
    dpi=300,
    title_fs=13,
    label_fs=11,
    tick_fs=10
):
    vals = pd.to_numeric(query_df[feature], errors="coerce")
    x = pd.to_numeric(query_df[x_query], errors="coerce")
    y = pd.to_numeric(query_df[y_query], errors="coerce")
    valid = vals.notna() & x.notna() & y.notna()
    vals_valid = vals[valid]

    if len(vals_valid) == 0:
        print(f"[SKIP] No valid data for {feature}")
        return

    if custom_scale is not None:
        vmin, vmax = custom_scale
    else:
        vmin, vmax = np.nanpercentile(vals_valid, percentile_range)

    fig, ax = plt.subplots(figsize=(width, height))

    ax.scatter(
        ref_df[x_ref],
        ref_df[y_ref],
        s=bg_size,
        alpha=bg_alpha,
        color=bg_color,
        linewidth=0,
        rasterized=True
    )

    sca = ax.scatter(
        x[valid],
        y[valid],
        c=vals_valid,
        cmap=cmap,
        s=fg_size,
        alpha=fg_alpha,
        edgecolors=edgecolor,
        linewidths=edgewidth,
        vmin=vmin,
        vmax=vmax,
        rasterized=True
    )

    cbar = plt.colorbar(sca, ax=ax)
    cbar.set_label(cbar_label if cbar_label is not None else feature, fontsize=label_fs)
    cbar.ax.tick_params(labelsize=tick_fs)

    ax.set_xlabel(x_ref, fontsize=label_fs)
    ax.set_ylabel(y_ref, fontsize=label_fs)
    ax.set_title(title if title is not None else feature, fontsize=title_fs)
    ax.tick_params(axis="both", labelsize=tick_fs)

    plt.tight_layout()
    if savepath is not None:
        cgm_savefig(plt.gcf(),savepath, dpi=dpi, bbox_inches="tight")
        cgm_savefig(plt.gcf(),Path(savepath).with_suffix(".tiff"), dpi=dpi, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.show()

def plot_query_categorical_on_ref_single(
    ref_df,
    query_df,
    feature,
    query_name,
    x_ref="DDR_dim1",
    y_ref="DDR_dim2",
    x_query="snap_dim1",
    y_query="snap_dim2",
    figsize=(6.5, 5.5),
    bg_color="lightgray",
    bg_alpha=0.25,
    bg_size=12,
    fg_size=42,
    fg_alpha=0.95,
    palette="Set2",
    title=None,
    savepath=None,
    dpi=300,
):
    if feature not in query_df.columns:
        print(f"[SKIP] {feature} not found in query_df")
        return

    plot_df = query_df[[x_query, y_query, feature]].copy()
    plot_df = plot_df.dropna(subset=[x_query, y_query, feature])

    if len(plot_df) == 0:
        print(f"[SKIP] No valid data for {feature}")
        return

    fig, ax = plt.subplots(figsize=figsize)

    ax.scatter(
        ref_df[x_ref],
        ref_df[y_ref],
        color=bg_color,
        alpha=bg_alpha,
        s=bg_size,
        linewidth=0
    )

    if feature in ["estimated_DM_TYPE", "DM_Type_from_eA1C"]:
        pal = estimated_dm_type_palette
    elif feature in ["DM_Type", "OGTT_DM_Type"]:
        pal = qobs_dm_type_palette
    else:
        pal = palette

    sns.scatterplot(
        data=plot_df,
        x=x_query,
        y=y_query,
        hue=feature,
        palette=pal,
        s=fg_size,
        alpha=fg_alpha,
        edgecolor="black",
        linewidth=0.35,
        ax=ax
    )

    ax.set_xlabel("Reference DDRTree Dim1", fontsize=12)
    ax.set_ylabel("Reference DDRTree Dim2", fontsize=12)
    ax.set_title(
        title if title is not None else f"{query_name}: {feature} on reference",
        fontsize=13
    )
    ax.tick_params(axis="both", labelsize=10)
    ax.legend(title=feature, bbox_to_anchor=(1.02, 1), loc="upper left")

    plt.tight_layout()

    if savepath is not None:
        cgm_savefig(plt.gcf(),savepath, dpi=dpi, bbox_inches="tight")
        cgm_savefig(plt.gcf(),Path(savepath).with_suffix(".tiff"), dpi=dpi, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})

    plt.show()

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def plot_query_pseudotime_on_ref_by_dmtype(
    ref_df,
    query_df,
    query_name,
    dm_col="DM_Type",
    dm_order=None,                     # 추가
    pt_col="mapped_Pseudotime",
    x_ref="DDR_dim1",
    y_ref="DDR_dim2",
    x_query="snap_dim1",
    y_query="snap_dim2",
    figdir=None,
    prefix=None,
    cmap="viridis",
    figsize=None,
    panel_width=5.2,
    panel_height=4.4,
    bg_color="lightgray",
    bg_alpha=0.25,
    bg_size=12,
    fg_size=40,
    fg_alpha=0.95,
    edgecolor="black",
    edgewidth=0.35,
    title_fs=12,
    label_fs=11,
    tick_fs=10,
    cbar_label="Mapped Pseudotime",
    dpi=600,
    show=True
):
    # ---------------------------------------------------------
    # 1) column check
    # ---------------------------------------------------------
    required_cols_ref = [x_ref, y_ref]
    required_cols_query = [dm_col, pt_col, x_query, y_query]

    missing_ref = [c for c in required_cols_ref if c not in ref_df.columns]
    missing_query = [c for c in required_cols_query if c not in query_df.columns]

    if missing_ref:
        print(f"[SKIP] Missing ref_df columns: {missing_ref}")
        return

    if missing_query:
        print(f"[SKIP] Missing query_df columns: {missing_query}")
        return

    # ---------------------------------------------------------
    # 2) clean data
    # ---------------------------------------------------------
    df = query_df.copy()

    df[pt_col] = pd.to_numeric(df[pt_col], errors="coerce")
    df[x_query] = pd.to_numeric(df[x_query], errors="coerce")
    df[y_query] = pd.to_numeric(df[y_query], errors="coerce")
    df[dm_col] = df[dm_col].astype(str)

    df = df.dropna(subset=[dm_col, pt_col, x_query, y_query]).copy()

    if df.shape[0] == 0:
        print("[SKIP] No valid rows after dropping NA")
        return

    # ---------------------------------------------------------
    # 3) dm order
    # ---------------------------------------------------------
    unique_dm = df[dm_col].astype(str).unique().tolist()

    if dm_order is None:
        # categorical이면 categorical order 사용
        if pd.api.types.is_categorical_dtype(query_df[dm_col]):
            dm_order_exist = [
                d for d in query_df[dm_col].cat.categories
                if str(d) in unique_dm
            ]
        else:
            dm_order_exist = sorted(unique_dm)
    else:
        dm_order_exist = [d for d in dm_order if d in unique_dm]

    if len(dm_order_exist) == 0:
        print(f"[SKIP] No valid groups found in {dm_col}")
        print(f"Available groups: {sorted(unique_dm)}")
        return

    n = len(dm_order_exist)

    # ---------------------------------------------------------
    # 4) figure size
    # ---------------------------------------------------------
    if figsize is None:
        figsize = (panel_width * n, panel_height)

    fig, axes = plt.subplots(
        1, n,
        figsize=figsize,
        sharex=True,
        sharey=True
    )

    if n == 1:
        axes = [axes]

    # ---------------------------------------------------------
    # 5) color scale
    # ---------------------------------------------------------
    vmin = df[pt_col].min()
    vmax = df[pt_col].max()

    sca = None

    # ---------------------------------------------------------
    # 6) draw panels
    # ---------------------------------------------------------
    for ax, dm in zip(axes, dm_order_exist):
        sub = df[df[dm_col].astype(str) == str(dm)].copy()

        # background REF
        ax.scatter(
            ref_df[x_ref],
            ref_df[y_ref],
            color=bg_color,
            alpha=bg_alpha,
            s=bg_size,
            linewidths=0,
            rasterized=True
        )

        # foreground query
        sca = ax.scatter(
            sub[x_query],
            sub[y_query],
            c=sub[pt_col],
            cmap=cmap,
            s=fg_size,
            alpha=fg_alpha,
            edgecolors=edgecolor,
            linewidths=edgewidth,
            vmin=vmin,
            vmax=vmax,
            rasterized=True
        )

        ax.set_title(
            f"{query_name}: {dm} (n={len(sub)})",
            fontsize=title_fs
        )
        ax.set_xlabel("Reference DDRTree Dim1", fontsize=label_fs)
        ax.set_ylabel("Reference DDRTree Dim2", fontsize=label_fs)
        ax.tick_params(axis="both", labelsize=tick_fs)

    # ---------------------------------------------------------
    # 7) colorbar
    # ---------------------------------------------------------
    fig.subplots_adjust(right=0.88, wspace=0.25)

    cax = fig.add_axes([0.90, 0.15, 0.015, 0.70])
    cbar = fig.colorbar(sca, cax=cax)
    cbar.set_label(cbar_label, fontsize=label_fs)
    cbar.ax.tick_params(labelsize=tick_fs)

    fig.tight_layout(rect=[0, 0, 0.88, 1])

    # ---------------------------------------------------------
    # 8) save
    # ---------------------------------------------------------
    if figdir is not None:
        figdir = Path(figdir)
        figdir.mkdir(parents=True, exist_ok=True)

        if prefix is None:
            prefix = f"{query_name}_mapped_pseudotime_on_ref_by_{dm_col}"

        save_base = figdir / prefix

        cgm_savefig(fig,
            save_base.with_suffix(".png"),
            dpi=300,
            bbox_inches="tight",
            facecolor="white",
            transparent=False
        )

        cgm_savefig(fig,
            save_base.with_suffix(".pdf"),
            bbox_inches="tight",
            facecolor="white",
            transparent=False
        )

        cgm_savefig(fig,
            save_base.with_suffix(".tiff"),
            dpi=dpi,
            bbox_inches="tight",
            facecolor="white",
            transparent=False,
            pil_kwargs={"compression": "tiff_lzw"}
        )

        print("Saved:")
        print(save_base.with_suffix(".png"))
        print(save_base.with_suffix(".pdf"))
        print(save_base.with_suffix(".tiff"))

    if show:
        plt.show()

    return fig, axes

def plot_emr_vs_pseudotime_pub(
    df,
    pt_col="mapped_Pseudotime",
    features=None,
    figdir=None,
    prefix="emr_vs_pseudotime_pub",
    ncols=4,
    figsize=None,
    title_map=None,
    scatter_size=20,
    scatter_alpha=0.5,
    point_color="black",
    line_color="red",
    line_width=2.0,
    lowess=True,
    add_stats=True,
    trim_percentile=None,
    panel_title_fs=11,
    label_fs=10,
    tick_fs=9,
    dpi=600,
):
    if features is None:
        print("[SKIP] features is None")
        return
    if title_map is None:
        title_map = {}

    features = [f for f in features if f in df.columns]
    if len(features) == 0:
        print(f"[SKIP] No valid features found for {prefix}")
        return

    n = len(features)
    nrows = int(np.ceil(n / ncols))

    if figsize is None:
        figsize = (4.1 * ncols, 3.6 * nrows)

    sns.set_style("white")
    fig, axes = plt.subplots(nrows, ncols, figsize=figsize)
    axes = np.array(axes).reshape(-1)

    for i, feat in enumerate(features):
        ax = axes[i]

        sub = df[[pt_col, feat]].copy()
        sub[pt_col] = pd.to_numeric(sub[pt_col], errors="coerce")
        sub[feat] = pd.to_numeric(sub[feat], errors="coerce")
        sub = sub.dropna()

        if len(sub) < 3:
            ax.axis("off")
            continue

        if trim_percentile is not None:
            lo, hi = np.nanpercentile(sub[feat], [trim_percentile, 100 - trim_percentile])
            sub_plot = sub[(sub[feat] >= lo) & (sub[feat] <= hi)].copy()
        else:
            sub_plot = sub.copy()

        sns.scatterplot(
            data=sub_plot,
            x=pt_col,
            y=feat,
            s=scatter_size,
            alpha=scatter_alpha,
            color=point_color,
            edgecolor=None,
            legend=False,
            ax=ax
        )

        sns.regplot(
            data=sub_plot,
            x=pt_col,
            y=feat,
            lowess=lowess,
            scatter=False,
            ci=None,
            line_kws={"color": line_color, "lw": line_width},
            ax=ax
        )

        if add_stats:
            r, p = spearmanr(sub[pt_col], sub[feat], nan_policy="omit")
            p_txt = "p < 0.001" if p < 0.001 else f"p = {p:.3f}"
            ax.text(
                0.03, 0.97,
                f"Spearman r = {r:.2f}\n{p_txt}",
                transform=ax.transAxes,
                ha="left", va="top",
                fontsize=8.5,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.8", alpha=0.9)
            )

        ax.set_title(title_map.get(feat, feat), fontsize=panel_title_fs, pad=8)
        ax.set_xlabel("Mapped pseudotime", fontsize=label_fs)
        ax.set_ylabel(title_map.get(feat, feat), fontsize=label_fs)
        ax.tick_params(axis="both", labelsize=tick_fs)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    for j in range(n, len(axes)):
        axes[j].axis("off")

    plt.tight_layout()

    if figdir is not None:
        cgm_savefig(plt.gcf(),Path(figdir) / f"{prefix}.png", dpi=dpi, bbox_inches="tight")
        cgm_savefig(plt.gcf(),Path(Path(figdir) / f"{prefix}.png").with_suffix(".tiff"), dpi=dpi, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
        cgm_savefig(plt.gcf(),Path(figdir) / f"{prefix}.pdf", dpi=dpi, bbox_inches="tight")
        cgm_savefig(plt.gcf(),Path(Path(figdir) / f"{prefix}.pdf").with_suffix(".tiff"), dpi=dpi, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})

    plt.show()

# %% SOURCE_BLOCK 18
# ============================================================
# Function: categorical features on reference DDRTree
# ============================================================

from pathlib import Path
import math

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


def plot_query_categorical_on_ref_grid(
    ref_df,
    query_df,
    features,
    query_name,
    figdir,
    prefix="categorical_on_ref",
    ncols=4,
    batch_size=7,
    ref_x_col="DDR_dim1",
    ref_y_col="DDR_dim2",
    query_x_col="snap_dim1",
    query_y_col="snap_dim2",
    ref_color="lightgray",
    ref_size=5,
    query_size=30,
    query_alpha=0.85,
    edgecolor="black",
    edgewidth=0.25,
    dpi=600,
):
    """
    Query의 categorical feature를 reference DDRTree 위에 표시한다.

    Parameters
    ----------
    ref_df : pandas.DataFrame
        Reference dataframe.
        기본 좌표 컬럼: DDR_dim1, DDR_dim2

    query_df : pandas.DataFrame
        Query dataframe.
        기본 좌표 컬럼: snap_dim1, snap_dim2

    features : list
        표시할 categorical feature 목록.

    query_name : str
        Figure title 및 저장 파일명에 사용할 query 이름.

    figdir : str or pathlib.Path
        저장 폴더.

    prefix : str
        저장 파일 prefix.

    ncols : int
        한 figure의 열 개수.

    batch_size : int
        한 figure에 표시할 최대 feature 개수.
    """

    # --------------------------------------------------------
    # 입력 확인
    # --------------------------------------------------------
    required_ref_cols = [ref_x_col, ref_y_col]
    required_query_cols = [query_x_col, query_y_col]

    missing_ref = [
        col for col in required_ref_cols
        if col not in ref_df.columns
    ]

    missing_query = [
        col for col in required_query_cols
        if col not in query_df.columns
    ]

    if missing_ref:
        raise ValueError(
            f"Reference coordinate columns are missing: {missing_ref}"
        )

    if missing_query:
        raise ValueError(
            f"Query coordinate columns are missing: {missing_query}"
        )

    valid_features = [
        feature
        for feature in features
        if feature in query_df.columns
    ]

    missing_features = [
        feature
        for feature in features
        if feature not in query_df.columns
    ]

    if missing_features:
        print(
            f"[Skipped missing features] {missing_features}"
        )

    if len(valid_features) == 0:
        raise ValueError(
            "No valid categorical features were found."
        )

    figdir = Path(figdir)
    figdir.mkdir(
        parents=True,
        exist_ok=True
    )

    # --------------------------------------------------------
    # 좌표 numeric 변환 및 NA 제거
    # --------------------------------------------------------
    ref_plot = ref_df.copy()
    query_plot = query_df.copy()

    ref_plot[ref_x_col] = pd.to_numeric(
        ref_plot[ref_x_col],
        errors="coerce"
    )

    ref_plot[ref_y_col] = pd.to_numeric(
        ref_plot[ref_y_col],
        errors="coerce"
    )

    query_plot[query_x_col] = pd.to_numeric(
        query_plot[query_x_col],
        errors="coerce"
    )

    query_plot[query_y_col] = pd.to_numeric(
        query_plot[query_y_col],
        errors="coerce"
    )

    ref_plot = ref_plot.dropna(
        subset=[ref_x_col, ref_y_col]
    )

    query_plot = query_plot.dropna(
        subset=[query_x_col, query_y_col]
    )

    # 모든 panel에서 동일한 좌표 범위 사용
    all_x = pd.concat(
        [
            ref_plot[ref_x_col],
            query_plot[query_x_col]
        ],
        ignore_index=True
    )

    all_y = pd.concat(
        [
            ref_plot[ref_y_col],
            query_plot[query_y_col]
        ],
        ignore_index=True
    )

    x_pad = max(
        (all_x.max() - all_x.min()) * 0.04,
        1e-6
    )

    y_pad = max(
        (all_y.max() - all_y.min()) * 0.04,
        1e-6
    )

    xlim = (
        all_x.min() - x_pad,
        all_x.max() + x_pad
    )

    ylim = (
        all_y.min() - y_pad,
        all_y.max() + y_pad
    )

    # --------------------------------------------------------
    # Feature batch별 figure 생성
    # --------------------------------------------------------
    for batch_start in range(
        0,
        len(valid_features),
        batch_size
    ):
        batch_features = valid_features[
            batch_start:batch_start + batch_size
        ]

        n_features = len(batch_features)
        nrows = math.ceil(n_features / ncols)

        fig, axes = plt.subplots(
            nrows=nrows,
            ncols=ncols,
            figsize=(
                4.0 * ncols,
                3.8 * nrows
            ),
            squeeze=False
        )

        axes = axes.flatten()

        for panel_index, feature in enumerate(
            batch_features
        ):
            ax = axes[panel_index]

            # Reference background
            ax.scatter(
                ref_plot[ref_x_col],
                ref_plot[ref_y_col],
                s=ref_size,
                c=ref_color,
                alpha=0.55,
                linewidths=0,
                rasterized=True,
                zorder=1
            )

            feature_df = query_plot[
                [
                    query_x_col,
                    query_y_col,
                    feature
                ]
            ].copy()

            # 결측치를 별도 범주로 표시
            feature_df[feature] = (
                feature_df[feature]
                .where(
                    feature_df[feature].notna(),
                    "Missing"
                )
            )

            # 숫자형 범주이면 수치 순서로 정렬
            non_missing = feature_df.loc[
                feature_df[feature] != "Missing",
                feature
            ]

            numeric_values = pd.to_numeric(
                non_missing,
                errors="coerce"
            )

            if (
                len(non_missing) > 0
                and numeric_values.notna().all()
            ):
                numeric_categories = sorted(
                    numeric_values.unique()
                )

                categories = [
                    str(int(value))
                    if float(value).is_integer()
                    else str(value)
                    for value in numeric_categories
                ]

                feature_df[feature] = (
                    feature_df[feature]
                    .astype(str)
                )

                if "Missing" in feature_df[feature].values:
                    categories.append("Missing")

            else:
                categories = sorted(
                    feature_df[feature]
                    .astype(str)
                    .unique(),
                    key=lambda x: (
                        x == "Missing",
                        x
                    )
                )

                feature_df[feature] = (
                    feature_df[feature]
                    .astype(str)
                )

            color_map = cgm_semantic_palette(feature, categories)

            # Query categories
            for category in categories:
                category_df = feature_df[
                    feature_df[feature] == category
                ]

                ax.scatter(
                    category_df[query_x_col],
                    category_df[query_y_col],
                    s=query_size,
                    color=color_map[category],
                    alpha=query_alpha,
                    edgecolors=edgecolor,
                    linewidths=edgewidth,
                    label=(
                        f"{category} "
                        f"(n={len(category_df)})"
                    ),
                    rasterized=True,
                    zorder=3
                )

            ax.set_xlim(xlim)
            ax.set_ylim(ylim)

            ax.set_title(
                feature,
                fontsize=11,
                pad=7
            )

            ax.set_xlabel("DDR dimension 1")
            ax.set_ylabel("DDR dimension 2")

            ax.legend(
                title=feature,
                fontsize=7,
                title_fontsize=8,
                frameon=False,
                markerscale=0.9,
                loc="best"
            )

            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)

        # 남는 panel 제거
        for panel_index in range(
            n_features,
            len(axes)
        ):
            axes[panel_index].axis("off")

        batch_number = (
            batch_start // batch_size
        ) + 1

        total_batches = math.ceil(
            len(valid_features) / batch_size
        )

        fig.suptitle(
            (
                f"{query_name}: categorical features "
                f"on reference DDRTree"
            ),
            fontsize=14,
            y=1.01
        )

        plt.tight_layout()

        if total_batches == 1:
            save_stem = (
                f"{query_name}_{prefix}"
            )
        else:
            save_stem = (
                f"{query_name}_{prefix}"
                f"_batch{batch_number}"
            )

        png_path = (
            figdir / f"{save_stem}.png"
        )

        pdf_path = (
            figdir / f"{save_stem}.pdf"
        )

        tiff_path = (
            figdir / f"{save_stem}.tiff"
        )

        cgm_savefig(fig,
            png_path,
            dpi=dpi,
            bbox_inches="tight",
            facecolor="white",
            transparent=False
        )

        cgm_savefig(fig,
            pdf_path,
            dpi=dpi,
            bbox_inches="tight",
            facecolor="white",
            transparent=False
        )

        cgm_savefig(fig,
            tiff_path,
            format="tiff",
            dpi=dpi,
            bbox_inches="tight",
            facecolor="white",
            transparent=False,
            pil_kwargs={
                "compression": "tiff_lzw"
            }
        )

        print(f"Saved: {png_path}")
        print(f"Saved: {pdf_path}")
        print(f"Saved: {tiff_path}")

        plt.show()
        plt.close(fig)

# %% SOURCE_BLOCK 19
# 전체 plot 크기 축소 비율
PLOT_SCALE = 0.8
def scale_figsize(figsize, scale=PLOT_SCALE):
    return (figsize[0] * scale, figsize[1] * scale)

# %% SOURCE_BLOCK 20

# ============================================================
# [FINAL CLEAN PATCH] Fixed paths, raw plotting, plotting statistics
# ============================================================
from pathlib import Path
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

from scipy.stats import kruskal, mannwhitneyu, spearmanr, chi2_contingency, fisher_exact
try:
    from statsmodels.stats.multitest import multipletests
except Exception:
    multipletests = None

# ------------------------------------------------------------
# Fixed DDRTree output path requested for this final build
# ------------------------------------------------------------
DDRTREE_REF_OUTDIR = Path("/CGM_PROJECT/results_ref_query_pipeline_v2/ddrtree_inputs")
DDRTREE_REF_OUTPUT = DDRTREE_REF_OUTDIR / "ddrtree_output.csv"

# ------------------------------------------------------------
# Current source CSV column contract
# No legacy alias mapping is used in this final build.
# ------------------------------------------------------------
RAW_CGM_PLOT_COLS = [
    "TITR",
    "TIR",
    "TAR",
    "HBGI",
    "TBR",
    "LBGI",
    "CV",
    "MAGE",
]

key_metrics = [
    "TIR",
    "TITR",
    "TAR",
    "HBGI",
    "TBR",
    "LBGI",
    "CV",
    "MAGE",
]

all_cgm_plot_cols = key_metrics
skew_metrics = ["TAR", "HBGI", "TBR", "LBGI", "MAGE"]

def validate_required_columns(df, required_cols, dataset_name="dataset"):
    missing = [c for c in required_cols if c not in df.columns]
    if missing:
        raise KeyError(
            f"[{dataset_name}] Missing required columns: {missing}\n"
            f"[{dataset_name}] Available columns: {df.columns.tolist()}"
        )
    print(f"[OK] {dataset_name}: required columns found ({len(required_cols)}).")
    return True

def existing_cols(df, cols):
    return [c for c in cols if c in df.columns]

# ------------------------------------------------------------
# P-value / FDR formatting
# Rule: <= 0.001 is displayed as P<0.001 or FDR<0.001.
# Otherwise, exact rounded value is displayed.
# ------------------------------------------------------------
def format_stat_value(p, digits=3):
    if p is None or pd.isna(p):
        return "NA"
    try:
        p = float(p)
    except Exception:
        return "NA"
    if p <= 0.001:
        return "<0.001"
    return f"{p:.{digits}f}"

def format_stat_label(p, label="P", digits=3):
    val = format_stat_value(p, digits=digits)
    if val == "NA":
        return f"{label}=NA"
    if val.startswith("<"):
        return f"{label}{val}"
    return f"{label}={val}"

def format_pvalue(p):
    # Backward-compatible value-only formatter.
    return format_stat_value(p, digits=3)

def bh_fdr(pvals):
    pvals = np.asarray(pvals, dtype=float)
    out = np.full(pvals.shape, np.nan, dtype=float)
    valid = np.isfinite(pvals)
    if valid.sum() == 0:
        return out
    if multipletests is not None:
        out[valid] = multipletests(pvals[valid], method="fdr_bh")[1]
        return out

    # Fallback Benjamini-Hochberg implementation
    p = pvals[valid]
    order = np.argsort(p)
    ranked = p[order]
    m = len(ranked)
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q_back = np.empty_like(q)
    q_back[order] = np.clip(q, 0, 1)
    out[valid] = q_back
    return out

def save_show(fig, figdir=None, prefix=None, savepath=None, dpi=600, save_pdf=True, save_tiff=True):
    if savepath is not None:
        savepath = Path(savepath)
        savepath.parent.mkdir(parents=True, exist_ok=True)
        stem = savepath.with_suffix("")
        if save_pdf:
            cgm_savefig(fig,stem.with_suffix(".pdf"), dpi=dpi, bbox_inches="tight", facecolor="white", transparent=False)
        if save_tiff:
            cgm_savefig(fig,
                stem.with_suffix(".tiff"), dpi=dpi, bbox_inches="tight",
                facecolor="white", transparent=False,
                pil_kwargs={"compression": "tiff_lzw"}
            )
    elif figdir is not None and prefix is not None:
        figdir = Path(figdir)
        figdir.mkdir(parents=True, exist_ok=True)
        if save_pdf:
            cgm_savefig(fig,figdir / f"{prefix}.pdf", dpi=dpi, bbox_inches="tight", facecolor="white", transparent=False)
        if save_tiff:
            cgm_savefig(fig,
                figdir / f"{prefix}.tiff", dpi=dpi, bbox_inches="tight",
                facecolor="white", transparent=False,
                pil_kwargs={"compression": "tiff_lzw"}
            )
    plt.show()

def _set_bottom_xtick_only(ax, i, ncols, nrows, rotation=90, labelsize=8):
    row_idx = i // ncols
    is_bottom_row = row_idx == nrows - 1
    if is_bottom_row:
        ax.tick_params(axis="x", rotation=rotation, labelsize=labelsize, labelbottom=True)
    else:
        ax.set_xlabel("")
        ax.tick_params(axis="x", labelbottom=False)

def compute_group_pvalue(df, group_col, value_col, order):
    sub = df[[group_col, value_col]].copy()
    sub[value_col] = pd.to_numeric(sub[value_col], errors="coerce")
    sub = sub.dropna(subset=[group_col, value_col]).copy()
    sub[group_col] = sub[group_col].astype(str)

    groups = []
    ns = {}
    for g in order:
        x = sub.loc[sub[group_col] == str(g), value_col].dropna().to_numpy()
        ns[str(g)] = len(x)
        if len(x) >= 2:
            groups.append(x)

    if len(groups) < 2:
        return np.nan, "NA", ns
    if len(groups) == 2:
        try:
            _, p = mannwhitneyu(groups[0], groups[1], alternative="two-sided")
        except Exception:
            p = np.nan
        return p, "Mann-Whitney U", ns

    try:
        _, p = kruskal(*groups)
    except Exception:
        p = np.nan
    return p, "Kruskal-Wallis", ns

# ------------------------------------------------------------
# Stacked bar helper: defined early to avoid NameError from later plotting cells.
# ------------------------------------------------------------
def plot_stacked_bar_fixed(
    count_table,
    color_map,
    normalize=True,
    title="Stacked barplot",
    ylabel="Percent",
    figsize=(8, 5),
    rotation=90,
    legend_title=None,
    savepath=None,
    annotate_counts=False,
    dpi=600,
):
    plot_df = count_table.copy()
    if normalize:
        denom = plot_df.sum(axis=1).replace(0, np.nan)
        plot_values = plot_df.div(denom, axis=0) * 100
    else:
        plot_values = plot_df.copy()
        ylabel = "Count"

    colors = [color_map.get(c, "gray") for c in plot_values.columns]

    fig, ax = plt.subplots(figsize=figsize)
    bottom = np.zeros(plot_values.shape[0], dtype=float)

    for col, color in zip(plot_values.columns, colors):
        vals = plot_values[col].fillna(0).to_numpy(dtype=float)
        ax.bar(
            np.arange(plot_values.shape[0]), vals, bottom=bottom,
            color=color, edgecolor="black", linewidth=0.6, label=col
        )
        if annotate_counts:
            raw_vals = plot_df[col].fillna(0).to_numpy(dtype=float)
            for xi, v, b, n in zip(np.arange(plot_values.shape[0]), vals, bottom, raw_vals):
                if v > 4:
                    ax.text(xi, b + v/2, f"{int(n)}", ha="center", va="center", fontsize=7)
        bottom += vals

    ax.set_xticks(np.arange(plot_values.shape[0]))
    ax.set_xticklabels(plot_values.index.astype(str), rotation=rotation, ha="right")
    ax.set_title(title)
    ax.set_xlabel("")
    ax.set_ylabel(ylabel)
    ax.legend(title=legend_title, bbox_to_anchor=(1.02, 1), loc="upper left", frameon=True)
    fig.tight_layout()

    if savepath is not None:
        save_show(fig, savepath=savepath, dpi=dpi)
    else:
        plt.show()

    return ax

# ------------------------------------------------------------
# Violin: raw values in, overall group test per feature, BH-FDR across panels.
# ------------------------------------------------------------
def plot_violin_by_cluster(
    df,
    cluster_col,
    features,
    order,
    palette,
    figdir,
    prefix,
    ncols=4,
    rotation=90,
    title_fs=12,
    label_fs=10,
    tick_fs=8,
    show_xlabel_only_bottom=True,
    show_xtick_only_bottom=True,
    title_map=None,
    add_stats=True,
    add_median=True,
    show_points=True,
    point_size=0.9,
    point_alpha=0.14,
    jitter=0.10,
    panel_w=3.75,
    panel_h=3.85,
    dpi=600,
):
    if title_map is None:
        title_map = {}

    features = [f for f in features if f in df.columns]
    if len(features) == 0:
        print(f"[SKIP] No valid features found for {prefix}")
        return pd.DataFrame()

    order_use = [str(x) for x in order if str(x) in df[cluster_col].astype(str).unique()]
    if len(order_use) == 0:
        print(f"[SKIP] No groups found for {prefix}")
        return pd.DataFrame()

    raw_pvals, tests, n_maps = [], [], []
    for f in features:
        p, test, ns = compute_group_pvalue(df, cluster_col, f, order_use)
        raw_pvals.append(p)
        tests.append(test)
        n_maps.append(ns)

    fdr_vals = bh_fdr(raw_pvals) if add_stats else np.asarray(raw_pvals, dtype=float)

    stat_table = pd.DataFrame({
        "feature": features,
        "test": tests,
        "p_value": raw_pvals,
        "FDR": fdr_vals,
    })
    for g in order_use:
        stat_table[f"n_{g}"] = [nm.get(g, 0) for nm in n_maps]

    n = len(features)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(panel_w * ncols, panel_h * nrows), squeeze=False)
    axes = axes.flatten()

    palette_use = palette
    if isinstance(palette, dict):
        palette_use = {g: palette[g] for g in order_use if g in palette}

    for i, feature in enumerate(features):
        ax = axes[i]
        sub = df[[cluster_col, feature]].copy()
        sub[cluster_col] = sub[cluster_col].astype(str)
        sub = sub[sub[cluster_col].isin(order_use)].copy()
        sub[feature] = pd.to_numeric(sub[feature], errors="coerce")
        sub = sub.dropna(subset=[cluster_col, feature])

        if sub.empty:
            ax.axis("off")
            continue

        cgm_draw_violin(ax, sub, cluster_col, feature, order_use, palette_use,
                        show_points=show_points, show_median=add_median)

        if add_stats:
            ax.text(
                0.98, 0.97, format_stat_label(fdr_vals[i], "FDR"),
                transform=ax.transAxes, ha="right", va="top", fontsize=6.8,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="0.8", alpha=0.85)
            )

        ax.set_title(title_map.get(feature, feature), fontsize=title_fs, pad=7)
        ax.set_ylabel(title_map.get(feature, feature), fontsize=label_fs)

        if show_xlabel_only_bottom:
            ax.set_xlabel("")
        else:
            ax.set_xlabel(cluster_col, fontsize=label_fs)

        if show_xtick_only_bottom:
            _set_bottom_xtick_only(ax, i, ncols, nrows, rotation=rotation, labelsize=tick_fs)
        else:
            ax.tick_params(axis="x", rotation=rotation, labelsize=tick_fs)
        ax.tick_params(axis="y", labelsize=tick_fs)

    for j in range(n, len(axes)):
        axes[j].axis("off")

    fig.tight_layout(h_pad=2.0, w_pad=1.0)
    save_show(fig, figdir=figdir, prefix=prefix, dpi=dpi)

    if add_stats:
        stat_path = Path(figdir) / f"{prefix}_statistics.csv"
        stat_table.to_csv(stat_path, index=False)
        print(f"[SAVED] {stat_path}")

    return stat_table

# ------------------------------------------------------------
# Boxplot: Kruskal-Wallis/MWU P annotation inside panel.
# ------------------------------------------------------------
def plot_boxplot_pseudotime_by_cluster(
    df,
    cluster_col,
    pt_col,
    order,
    palette,
    title,
    figdir,
    prefix,
    figsize=(6, 5),
    rotation=40,
    title_fs=13,
    label_fs=12,
    tick_fs=10,
    dpi=600,
    save_pdf=True,
    save_tiff=True,
    show=True,
    add_stats=True,
):
    figdir = Path(figdir)
    figdir.mkdir(parents=True, exist_ok=True)

    df2 = df[[cluster_col, pt_col]].copy()
    df2[cluster_col] = df2[cluster_col].astype(str)
    df2[pt_col] = pd.to_numeric(df2[pt_col], errors="coerce")
    df2 = df2.dropna(subset=[cluster_col, pt_col]).copy()

    order_use = [str(x) for x in order if str(x) in df2[cluster_col].unique()]
    if len(order_use) == 0:
        raise ValueError("No valid cluster labels found for plotting.")

    df2 = df2[df2[cluster_col].isin(order_use)].copy()
    df2[cluster_col] = pd.Categorical(df2[cluster_col], categories=order_use, ordered=True)
    palette_use = {k: palette[k] for k in order_use if isinstance(palette, dict) and k in palette}

    p_val, test_name, ns = compute_group_pvalue(df2, cluster_col, pt_col, order_use)

    fig, ax = plt.subplots(figsize=figsize)
    sns.boxplot(data=df2, x=cluster_col, y=pt_col, order=order_use, palette=palette_use or palette, ax=ax)

    ax.set_xticklabels(ax.get_xticklabels(), rotation=rotation, ha="right", fontsize=tick_fs)
    ax.tick_params(axis="y", labelsize=tick_fs)
    ax.set_xlabel(cluster_col, fontsize=label_fs)
    ax.set_ylabel(pt_col, fontsize=label_fs)
    ax.set_title(title, fontsize=title_fs)

    if add_stats:
        ax.text(
            0.98, 0.98, format_stat_label(p_val, "P"),
            transform=ax.transAxes, ha="right", va="top", fontsize=8,
            bbox=dict(facecolor="white", edgecolor="lightgray", linewidth=0.5, pad=0.2),
            zorder=20
        )

    fig.tight_layout()

    saved_files = []
    if save_pdf:
        pdf_path = figdir / f"{prefix}.pdf"
        cgm_savefig(fig,pdf_path, bbox_inches="tight", facecolor="white", transparent=False)
        saved_files.append(pdf_path)
    if save_tiff:
        tiff_path = figdir / f"{prefix}.tiff"
        cgm_savefig(fig,tiff_path, dpi=dpi, bbox_inches="tight", facecolor="white", transparent=False, pil_kwargs={"compression": "tiff_lzw"})
        saved_files.append(tiff_path)

    stat_df = pd.DataFrame([{
        "feature": pt_col,
        "test": test_name,
        "p_value": p_val,
        **{f"n_{g}": ns.get(g, 0) for g in order_use}
    }])
    stat_path = figdir / f"{prefix}_statistics.csv"
    stat_df.to_csv(stat_path, index=False)
    print(f"[SAVED] {stat_path}")
    display(stat_df)

    if show:
        plt.show()
    else:
        plt.close(fig)

    return fig, ax, stat_df

# ------------------------------------------------------------
# Regplot against pseudotime: Spearman P + BH-FDR across panels.
# ------------------------------------------------------------
def plot_vs_pseudotime(
    df,
    pt_col,
    features,
    figdir,
    prefix,
    ncols=4,
    figsize=None,
    title_prefix="",
    scatter_size=12,
    scatter_alpha=0.35,
    line_color="red",
    title_fs=11,
    label_fs=10,
    tick_fs=9,
    add_stats=True,
    trim_percentile=None,
    dpi=600,
):
    features = [f for f in features if f in df.columns]
    if len(features) == 0:
        print(f"[SKIP] No valid features found for {prefix}")
        return pd.DataFrame()

    stat_rows = []
    panel_data = {}

    for feat in features:
        sub = df[[pt_col, feat]].copy()
        sub[feat] = pd.to_numeric(sub[feat], errors="coerce")
        sub[pt_col] = pd.to_numeric(sub[pt_col], errors="coerce")
        sub = sub.dropna().copy()

        if trim_percentile is not None and len(sub) >= 3:
            lo, hi = np.nanpercentile(sub[feat], [trim_percentile, 100 - trim_percentile])
            sub_plot = sub[(sub[feat] >= lo) & (sub[feat] <= hi)].copy()
        else:
            sub_plot = sub.copy()

        if len(sub) >= 3:
            try:
                r, p = spearmanr(sub[pt_col], sub[feat], nan_policy="omit")
            except Exception:
                r, p = np.nan, np.nan
        else:
            r, p = np.nan, np.nan

        stat_rows.append({"feature": feat, "n": len(sub), "spearman_r": r, "p_value": p})
        panel_data[feat] = sub_plot

    stat_df = pd.DataFrame(stat_rows)
    stat_df["FDR"] = bh_fdr(stat_df["p_value"].values)

    n = len(features)
    nrows = int(np.ceil(n / ncols))
    if figsize is None:
        figsize = (3.8 * ncols, 3.4 * nrows)

    fig, axes = plt.subplots(nrows, ncols, figsize=figsize, squeeze=False)
    axes = axes.flatten()

    for i, feat in enumerate(features):
        ax = axes[i]
        sub_plot = panel_data[feat]

        if len(sub_plot) < 3:
            ax.axis("off")
            continue

        sns.regplot(
            data=sub_plot,
            x=pt_col,
            y=feat,
            scatter_kws={"s": scatter_size, "alpha": scatter_alpha, "color": "black", "rasterized": True},
            line_kws={"color": line_color, "lw": 2},
            lowess=True,
            ax=ax,
        )

        if add_stats:
            row = stat_df.loc[stat_df["feature"] == feat].iloc[0]
            ax.text(
                0.04, 0.96,
                f"Spearman r={row['spearman_r']:.2f}\n{format_stat_label(row['FDR'], 'FDR')}",
                transform=ax.transAxes, ha="left", va="top", fontsize=8,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.8", alpha=0.85)
            )

        ax.set_title(f"{title_prefix}{feat}", fontsize=title_fs, pad=10)
        ax.set_ylabel(feat, fontsize=label_fs)
        ax.tick_params(axis="both", labelsize=tick_fs)

        row_idx = i // ncols
        if row_idx == nrows - 1:
            ax.set_xlabel(pt_col, fontsize=label_fs)
        else:
            ax.set_xlabel("")
            ax.tick_params(axis="x", labelbottom=False)

    for j in range(n, len(axes)):
        axes[j].axis("off")

    fig.tight_layout(h_pad=2.0, w_pad=1.0)
    save_show(fig, figdir=figdir, prefix=prefix, dpi=dpi)

    stat_path = Path(figdir) / f"{prefix}_statistics.csv"
    stat_df.to_csv(stat_path, index=False)
    print(f"[SAVED] {stat_path}")

    return stat_df

print("[FINAL CLEAN PATCH LOADED]")
print("DDRTREE_REF_OUTPUT:", DDRTREE_REF_OUTPUT)
print("RAW_CGM_PLOT_COLS:", RAW_CGM_PLOT_COLS)


# ------------------------------------------------------------
# Numeric feature map helper retained from original notebook
# ------------------------------------------------------------
def plot_query_numeric_on_ref_grid(
    ref_df, query_df, features,
    figdir=None,
    prefix="query_numeric_on_ref",
    x_ref="DDR_dim1",
    y_ref="DDR_dim2",
    x_query="snap_dim1",
    y_query="snap_dim2",
    cmap="coolwarm",
    custom_scales=None,
    percentile_range=(5, 95),
    title_map=None,
    ncols=4,
    row_height=3.7,
    bg_color="lightgray",
    bg_alpha=0.25,
    bg_size=10,
    fg_size=24,
    fg_alpha=0.95,
    dpi=600,
):
    if custom_scales is None:
        custom_scales = {}
    if title_map is None:
        title_map = {}
    features = [f for f in features if f in query_df.columns]
    if len(features) == 0:
        print(f"[SKIP] No valid features found for {prefix}")
        return

    n = len(features)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(4.0 * ncols, row_height * nrows),
        squeeze=False,
    )
    axes = axes.flatten()

    for i, feat in enumerate(features):
        ax = axes[i]
        ax.scatter(
            ref_df[x_ref], ref_df[y_ref],
            color=bg_color, alpha=bg_alpha,
            s=bg_size, linewidth=0, rasterized=True,
        )
        vals = pd.to_numeric(query_df[feat], errors="coerce")
        x = pd.to_numeric(query_df[x_query], errors="coerce")
        y = pd.to_numeric(query_df[y_query], errors="coerce")
        valid = vals.notna() & x.notna() & y.notna()
        vals_valid = vals[valid]
        if len(vals_valid) == 0:
            ax.axis("off")
            continue
        if feat in custom_scales:
            vmin, vmax = custom_scales[feat]
        else:
            vmin, vmax = np.nanpercentile(vals_valid, percentile_range)
        sca = ax.scatter(
            x[valid], y[valid],
            c=vals_valid, cmap=cmap,
            s=fg_size, alpha=fg_alpha,
            linewidth=0,
            vmin=vmin, vmax=vmax,
            rasterized=True,
        )
        cbar = plt.colorbar(sca, ax=ax, fraction=0.046, pad=0.04)
        cbar.ax.tick_params(labelsize=7)
        ax.set_title(title_map.get(feat, feat), fontsize=10, pad=12)
        ax.set_xlabel("Reference DDRTree Dim1")
        ax.set_ylabel("Reference DDRTree Dim2")
        _set_bottom_xtick_only(ax, i, ncols, nrows, rotation=0, labelsize=8)

    for j in range(n, len(axes)):
        axes[j].axis("off")
    plt.tight_layout(pad=1.2, h_pad=2.0, w_pad=1.2)
    if figdir is not None:
        save_show(fig, figdir=figdir, prefix=prefix, dpi=dpi, save_pdf=True)
    else:
        plt.show()




def save_figure_all_formats(fig, figdir, prefix, dpi=600, save_pdf=True, save_tiff=True):
    figdir = Path(figdir)
    figdir.mkdir(parents=True, exist_ok=True)
    if save_pdf:
        cgm_savefig(fig,figdir / f"{prefix}.pdf", dpi=dpi, bbox_inches="tight", facecolor="white", transparent=False)
    if save_tiff:
        cgm_savefig(fig,
            figdir / f"{prefix}.tiff", dpi=dpi, bbox_inches="tight",
            facecolor="white", transparent=False,
            pil_kwargs={"compression": "tiff_lzw"}
        )

print("[FINAL PLOT/STATS PATCH LOADED]")

# %% SOURCE_BLOCK 21

# ============================================================
# [PATCH] RAW-vs-MODEL data separation + column validation
# ============================================================
# Rule:
# - key_metrics are the 8 standardized CGM metric names in the CURRENT CSV files.
# - UMAP / DDRTree / mapping models use preprocessed values from preprocess_features().
# - Plots use RAW values copied from the original CSV rows aligned to AnnData.obs.
# - No old column-alias conversion is used here because source CSV column names were fixed.

RAW_CGM_PLOT_COLS = key_metrics.copy()

def validate_cgm_input_columns(df, dataset_name, required_cols=None, optional_cols=None):
    """Print and raise if the standardized CGM columns required by this notebook are absent."""
    if required_cols is None:
        required_cols = key_metrics
    if optional_cols is None:
        optional_cols = extra_cgm_cols

    required_missing = [c for c in required_cols if c not in df.columns]
    optional_missing = [c for c in optional_cols if c not in df.columns]

    print(f"[{dataset_name}] required CGM columns checked:")
    print("  required:", required_cols)
    print("  missing required:", required_missing)
    print("  missing optional:", optional_missing)

    if required_missing:
        raise KeyError(
            f"[{dataset_name}] Missing required CGM columns: {required_missing}\n"
            f"Available columns: {df.columns.tolist()}"
        )

    return {
        "required_missing": required_missing,
        "optional_missing": optional_missing,
    }


def make_raw_obs_for_plotting(raw_df, obs_df, id_col, cgm_cols=None, meta_cols=None, dataset_name="dataset"):
    """
    Build plot/mapping obs with RAW CGM values from the original CSV,
    aligned to the current AnnData.obs index.

    raw_df   : original CSV dataframe before preprocess_features()
    obs_df   : AnnData.obs containing DDRTree/UMAP/cluster/mapping metadata
    id_col   : ID column used to align raw rows and obs rows
    cgm_cols : standardized raw CGM metric columns to copy
    meta_cols: metadata columns to copy from obs_df
    """
    if cgm_cols is None:
        cgm_cols = RAW_CGM_PLOT_COLS
    if meta_cols is None:
        meta_cols = []

    missing_raw = [c for c in cgm_cols if c not in raw_df.columns]
    if missing_raw:
        raise KeyError(
            f"[{dataset_name}] Raw CGM columns missing in original CSV: {missing_raw}\n"
            f"Available raw columns: {raw_df.columns.tolist()}"
        )
    if id_col not in raw_df.columns:
        raise KeyError(f"[{dataset_name}] id_col '{id_col}' not found in raw_df.")

    raw = raw_df.copy()
    raw[id_col] = raw[id_col].astype(str)
    raw = raw.drop_duplicates(subset=[id_col], keep="first").set_index(id_col, drop=False)

    obs = obs_df.copy()
    obs.index = obs.index.astype(str)

    out = raw.reindex(obs.index)[[id_col] + list(cgm_cols)].copy()
    out.index = obs.index

    for c in cgm_cols:
        out[c] = pd.to_numeric(out[c], errors="coerce")

    for c in meta_cols:
        if c in obs.columns:
            out[c] = obs[c].values

    # Standardize cluster labels to final abbreviations where relevant.
    for c in ["clinical_cluster", "mapped_clinical_cluster"]:
        if c in out.columns:
            out[c] = normalize_cluster_abbr(out[c])

    print(f"[{dataset_name}] raw plotting obs shape:", out.shape)
    print(f"[{dataset_name}] raw CGM columns:", [c for c in cgm_cols if c in out.columns])
    print(f"[{dataset_name}] rows with any missing raw CGM:",
          int(out[list(cgm_cols)].isna().any(axis=1).sum()))

    return out


def assert_raw_plot_values(df, features, label):
    """Quick guardrail: raw CGM plots should not look like standardized z-scores."""
    features = [f for f in features if f in df.columns]
    if not features:
        print(f"[{label}] No features to check.")
        return

    desc = df[features].apply(pd.to_numeric, errors="coerce").describe().T
    display(desc[["count", "mean", "std", "min", "25%", "50%", "75%", "max"]])

    suspicious = []
    for f in features:
        x = pd.to_numeric(df[f], errors="coerce").dropna()
        if len(x) == 0:
            continue
        if abs(x.mean()) < 0.5 and x.std() < 3 and x.min() > -10 and x.max() < 10:
            suspicious.append(f)

    if suspicious:
        print(f"[WARN] {label}: these columns look possibly scaled/transformed, check raw source:", suspicious)
    else:
        print(f"[OK] {label}: values do not look like generic z-scaled data.")

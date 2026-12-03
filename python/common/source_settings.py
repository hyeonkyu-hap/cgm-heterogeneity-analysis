from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# 원본 cell 10; 경로는 config로 이동. Medication_Count 정의는 사용자의 확정 사항을 반영.
REF_NAME = "REF"

PATIENT_NAME = "CMC_patient"

PATIENT_NAME_TOTAL = "CMC_patient_TOTAL"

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

_cluster2_color_order = [
    "SE",
    "EHHR",
    "MH",
    "HLV",
    "HHV",
]

cluster2_palette = [CGM_PHENOTYPE_COLORS[g] for g in _cluster2_color_order]

cluster2_color_map = dict(CGM_PHENOTYPE_COLORS)

cluster2_order = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]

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

ref_dm_type_order = estimated_dm_type_order.copy()

ref_dm_type_palette = estimated_dm_type_palette.copy()

ea1c_dm_order = estimated_dm_type_order.copy()

ea1c_dm_palette = estimated_dm_type_palette.copy()

dm_type_order = estimated_dm_type_order.copy()

dm_type_palette = estimated_dm_type_palette.copy()

dm_palette = estimated_dm_type_palette.copy()

dm_palette_use = estimated_dm_type_palette.copy()

ea1c_dm_palette = estimated_dm_type_palette.copy()

dm_palette_qobs_use = qobs_dm_type_palette.copy()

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

emr_numeric_candidates = [
    "BMI", "insulin 0", "c-peptide 0", "DM_Duration", "FBS",
    "SysBP", "DiaBP", "TC", "TG", "HDL", "LDL", "BUN", "Cr", "GFR",
    "AST", "ALT", "HbA1c","CGM",
    "Medication_Count", "Insulin", "HOMA_IR", "HOMA_B", "Matsuda", "DI","CPI", "IGI"
]

emr_categorical_candidates = [
    "Sex",  "DM_Type", "Metformin", "Dppiv", "SU", "SGLT2i", "TZD", "Insulin_Code_yes", "Insulin"
]

medication_cols = ["Metformin", "Dppiv", "SU", "SGLT2i", "TZD"]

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

assert cluster2_order == [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]

assert set(cluster2_order) == set(cluster2_color_map)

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
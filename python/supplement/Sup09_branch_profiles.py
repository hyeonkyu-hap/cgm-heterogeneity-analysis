# Used by manuscript/response entries: Sup09
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Sup09 | Three-path CGM/clinical/body profiles
# Response: No verified counterpart
# Shared execution group: Sup09 (same run may contain DIFFERENT panels)
# Input keys: cmc
# Edit / trace: session.trace("Sup09")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Sup09: Three-path CGM/clinical/body profiles
원본 셀: [97, 233]
필요 입력: ['cmc']
상태: partial_source
여기서는 raw CGM 기술적 곡선만 연결. 최신 임상·체성분 adjusted 곡선 원본 필요; cell98/100은 archive에 보존.

실행: Workbench의 session.run("Sup09")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

# =============================
# [13-11] Features for branch-specific analysis
# =============================
branch_emr_features = [
    c for c in [
        "TC", "TG", "HbA1c", "Medication_Count", "DM_Duration",
        "bodywater", "musclemass", "fatmass", "fatpercent", "vfa"
    ]
    if c in qobs.columns
]

branch_beta_features = [
    c for c in [
        "DI", "Matsuda","CPI", "HOMA_IR", "HOMA_B", "IGI"
    ]
    if c in qobs.columns
]

branch_cgm_features = existing_cols(qobs, RAW_CGM_PLOT_COLS)

branch_title_map = {
    "DI": "Disposition index",
    "Matsuda": "Matsuda index",
            "CPI": "C-Peptide index",
    "HOMA_IR": "HOMA-IR",
    "HOMA_B": "HOMA-B",
    "TC": "Total cholesterol",
    "TG": "Triglycerides",
    "HbA1c": "HbA1c (%)",
    "Medication_Count": "DM medication number",
    "DM_Duration": "DM duration",
    "bodywater": "Body water",
    "musclemass": "Muscle mass",
    "fatmass": "Fat mass",
    "fatpercent": "Body fat (%)",
    "vfa": "Visceral fat area",
    "IGI": "Insulinogenic index",
    "TITR": "TITR",
    "TIR": "TIR",
    "TAR": "TAR",
    "HBGI": "HBGI",
    "TBR": "TBR",
    "LBGI": "LBGI",
    "CV": "CV",
    "MAGE": "MAGE",
}
# =============================
# Fig. S6A-C: CMC branch-specific pseudotime vs raw CGM
# =============================
branch_cgm_features_raw = cgm_plot_cols_raw

# branch_title_map도 raw feature 이름 기준으로 통일
branch_title_map_raw = {
    **branch_title_map,
    **cgm_title_map_raw
}

for bname in ["branch_eug", "branch_highCV", "branch_lowCV"]:
    pt_col = f"{bname}_pt_norm"

    plot_emr_vs_pseudotime_pub(
        df=qobs_plot[qobs_plot[pt_col].notna()].copy(),
        pt_col=pt_col,
        features=branch_cgm_features_raw,
        figdir=FIGDIR,
        prefix=f"{PATIENT_NAME_TOTAL}_{bname}_cgm_vs_pt_FIGS6ABC_RAW",
        ncols=4,
        figsize=(12, 6),
        title_map=branch_title_map_raw,
        trim_percentile=1
    )

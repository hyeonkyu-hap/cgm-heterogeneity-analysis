# Used by manuscript/response entries: Sup05B
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Sup05B | CMC CGM phenotype heatmap
# Response: No verified counterpart
# Shared execution group: Sup05B (same run may contain DIFFERENT panels)
# Input keys: cmc
# Edit / trace: session.trace("Sup05B")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Sup05B: CMC CGM phenotype heatmap
원본 셀: [50]
필요 입력: ['cmc']
상태: needs_method_review
Fig1D와 같은 mean/SD 군요약 helper. 공통 함수 편집 시 두 그림 동시 영향.

실행: Workbench의 session.run("Sup05B")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

# -----------------------------
# [12-3] CGM heatmap by clinical_cluster
# -----------------------------
patient_core_cgm_cols = existing_cols(qobs, RAW_CGM_PLOT_COLS)

plot_heatmap_by_cluster_mean(
    df=qobs,
    cluster_col="mapped_clinical_cluster",
    features=patient_core_cgm_cols,
    order=cluster2_order,
    figdir=FIGDIR,
    prefix=f"{PATIENT_NAME_TOTAL}_FINAL_cgm_heatmap_RAW",
    rename_map={
        "TITR": "TITR",
        "TIR": "70–180",
        "TAR": ">180",
        "HBGI": "HBGI",
        "TBR": "<70",
        "LBGI": "LBGI",
        "CV": "CV",
        "MAGE": "MAGE"
    },
    title=f"{PATIENT_NAME_TOTAL}: Raw CGM phenotype across clinical_cluster_FIGS3B",
    add_group_labels=True,
    group_boundaries=[2, 4, 6],
    group_labels=[
        "Euglycemia",
        "Hyperglycemia",
        "Hypoglycemia",
        "Variability"
    ],
    group_centers=[1, 3, 5, 7],
    group_colors=[
        "forestgreen",
        "firebrick",
        "royalblue",
        "purple"
    ],
    top_margin=0.82
)

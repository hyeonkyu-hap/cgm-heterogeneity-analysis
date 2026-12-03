# Used by manuscript/response entries: Fig01D
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig01D | REF phenotype CGM heatmap
# Response: No verified counterpart
# Shared execution group: Fig01D (same run may contain DIFFERENT panels)
# Input keys: ref
# Edit / trace: session.trace("Fig01D")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig01D: REF phenotype CGM heatmap
원본 셀: [216, 14]
필요 입력: ['ref']
상태: needs_method_review
원본 helper는 군 평균의 군간 mean/SD 표준화. 현 범례의 overall cohort 표현과 대조 필요.

실행: Workbench의 session.run("Fig01D")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

plot_heatmap_by_cluster_mean(
    df=robs if "robs" in globals() else ref.obs,
    cluster_col="clinical_cluster",
    features=ref_cgm_plot_cols,
    order=cluster2_order,
    figdir=FIGDIR,
    prefix="REF_cluster_cgm_heatmap_grouped_RAW",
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
    title="REF FINAL: Raw CGM phenotype across clinical_cluster_FIG1D",
    add_group_labels=True,
    group_boundaries=[2, 4, 6],
    group_labels=["Euglycemia", "Hyperglycemia", "Hypoglycemia", "Variability"],
    group_centers=[1, 3, 5, 7],
    group_colors=["forestgreen", "firebrick", "royalblue", "purple"],
    top_margin=0.82
)

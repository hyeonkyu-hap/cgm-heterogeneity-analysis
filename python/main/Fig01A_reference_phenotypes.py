# Used by manuscript/response entries: Fig01A
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig01A | REF phenotype landscape
# Response: No verified counterpart
# Shared execution group: Fig01A (same run may contain DIFFERENT panels)
# Input keys: ref
# Edit / trace: session.trace("Fig01A")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig01A: REF phenotype landscape
원본 셀: [24]
필요 입력: ['ref']
상태: source_available


실행: Workbench의 session.run("Fig01A")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

plot_ddr_scatter_by_category(
    df=robs if "robs" in globals() else ref.obs,
    x_col="DDR_dim1",
    y_col="DDR_dim2",
    hue_col="clinical_cluster",
    title="REF FINAL: DDRTree colored by clinical_cluster",
    order=cluster2_order,
    palette=cluster2_color_map,
    savepath=FIGDIR / "REF_FINAL_ddrtree_by_clinical_cluster_FIG1A.pdf"
)

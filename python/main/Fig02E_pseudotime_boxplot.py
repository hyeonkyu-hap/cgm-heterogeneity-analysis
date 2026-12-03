# Used by manuscript/response entries: Fig02E
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig02E | Phenotype pseudotime distributions
# Response: No verified counterpart
# Shared execution group: Fig02E (same run may contain DIFFERENT panels)
# Input keys: ref
# Edit / trace: session.trace("Fig02E")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig02E: Phenotype pseudotime distributions
원본 셀: [212]
필요 입력: ['ref']
상태: source_available


실행: Workbench의 session.run("Fig02E")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

# ============================================================
# FIG2E 실행
# ============================================================

plot_boxplot_pseudotime_by_cluster(
    df=robs if "robs" in globals() else ref.obs,
    cluster_col="clinical_cluster",
    pt_col="Pseudotime",
    order=cluster2_order,
    palette=cluster2_color_map,
    title="REF: Pseudotime across clinical_cluster_FIG2E",
    figdir=FIGDIR,
    prefix="REFL_pseudotime_boxplot_cluster2_FIG2E",
    figsize=(6, 5),
    rotation=40,
    title_fs=13,
    label_fs=12,
    tick_fs=10,
    add_stats=True
)

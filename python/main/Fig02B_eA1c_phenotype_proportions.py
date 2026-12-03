# Used by manuscript/response entries: Fig02B
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig02B | Phenotype proportions by eA1c category
# Response: No verified counterpart
# Shared execution group: Fig02B (same run may contain DIFFERENT panels)
# Input keys: ref
# Edit / trace: session.trace("Fig02B")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig02B: Phenotype proportions by eA1c category
원본 셀: [42]
필요 입력: ['ref']
상태: source_available


실행: Workbench의 session.run("Fig02B")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

from pathlib import Path

# ------------------------------------------------------------
# REF: clinical cluster proportion by estimated_DM_TYPE
# ------------------------------------------------------------
count_ref_cluster_by_est_dm = pd.crosstab(
    ref.obs["estimated_DM_TYPE"],
    ref.obs["clinical_cluster"]
)

count_ref_cluster_by_est_dm = count_ref_cluster_by_est_dm.reindex(
    index=estimated_dm_type_order,
    columns=cluster2_order,
    fill_value=0
)

savepath = Path(FIGDIR) / "REF_clinical_cluster_proportion_by_estimated_DM_TYPE_FIG2B"

plot_stacked_bar_fixed(
    count_table=count_ref_cluster_by_est_dm,
    color_map=cluster2_color_map,
    normalize=True,
    title="REF: clinical cluster proportion by eA1c-estimated DM type_FIG2B",
    ylabel="Proportion (%)",
    figsize=(6, 5),
    rotation=35,
    legend_title="Clinical cluster",
    savepath=savepath
)

display(count_ref_cluster_by_est_dm)

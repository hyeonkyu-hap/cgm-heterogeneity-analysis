# Used by manuscript/response entries: Sup07A
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Sup07A | Pseudotime by clinical status
# Response: No verified counterpart
# Shared execution group: Sup07A (same run may contain DIFFERENT panels)
# Input keys: ref, cmc
# Edit / trace: session.trace("Sup07A")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Sup07A: Pseudotime by clinical status
원본 셀: [79, 80]
필요 입력: ['ref', 'cmc']
상태: source_available


실행: Workbench의 session.run("Sup07A")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

# -----------------------------
# [12-5] NGT/preDM/DM별 mapped pseudotime on ref
# -----------------------------
fig, axes = plot_query_pseudotime_on_ref_by_dmtype(
    ref_df=robs,
    query_df=qobs,
    query_name=PATIENT_NAME_TOTAL,
    dm_col="OGTT_DM_Type",
    dm_order=["NGT", "preDM", "DM"],
    pt_col="mapped_Pseudotime",
    figdir=FIGDIR,
    prefix=f"{PATIENT_NAME_TOTAL}_mapped_pseudotime_on_ref_by_OGTT_DMType_FIGS5A",
    cmap="viridis",
    fg_size=48,
    edgecolor="black",
    edgewidth=0.4,
    panel_width=5.8,
    panel_height=4.8
)

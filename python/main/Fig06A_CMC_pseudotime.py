# Used by manuscript/response entries: Fig06A
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig06A | CMC mapped pseudotime
# Response: No verified counterpart
# Shared execution group: Fig06A (same run may contain DIFFERENT panels)
# Input keys: ref, cmc
# Edit / trace: session.trace("Fig06A")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig06A: CMC mapped pseudotime
원본 셀: [76, 77]
필요 입력: ['ref', 'cmc']
상태: source_available


실행: Workbench의 session.run("Fig06A")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

fig, ax = plot_query_pseudotime_on_ref_all(
    ref_df=robs,
    query_df=qobs,
    query_name=PATIENT_NAME_TOTAL,
    pt_col="mapped_Pseudotime",
    figdir=FIGDIR,
    prefix=f"{PATIENT_NAME_TOTAL}_mapped_pseudotime_on_ref_all_FIG5A",
    cmap="viridis",
    fg_size=80,
    edgecolor="black",
    edgewidth=0.4,
    figsize=(6, 5),
    title=f"{PATIENT_NAME_TOTAL}: mapped pseudotime on reference"
)

# Used by manuscript/response entries: Fig02D
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig02D | Input metrics versus REF pseudotime
# Response: No verified counterpart
# Shared execution group: Fig02D (same run may contain DIFFERENT panels)
# Input keys: ref
# Edit / trace: session.trace("Fig02D")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig02D: Input metrics versus REF pseudotime
원본 셀: [232]
필요 입력: ['ref']
상태: source_available
입력 지표와 유도 pseudotime의 기술적 연관; 독립 검증으로 해석하지 않음.

실행: Workbench의 session.run("Fig02D")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

plot_vs_pseudotime(
    df=robs_plot.dropna(subset=["Pseudotime"] + cgm_plot_cols_raw).copy(),
    pt_col="Pseudotime",
    features=cgm_plot_cols_raw,
    figdir=FIGDIR,
    prefix="REF_cgm_vs_pseudotime_FIG2D_RAW",
    ncols=4,
    figsize=(16, 8),
    title_prefix="",
    add_stats=True
)

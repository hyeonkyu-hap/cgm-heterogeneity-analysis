# Used by manuscript/response entries: Fig02C
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig02C | REF pseudotime landscape
# Response: No verified counterpart
# Shared execution group: Fig02C (same run may contain DIFFERENT panels)
# Input keys: ref
# Edit / trace: session.trace("Fig02C")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig02C: REF pseudotime landscape
원본 셀: [46]
필요 입력: ['ref']
상태: source_available


실행: Workbench의 session.run("Fig02C")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

plot_ddr_scatter_pseudotime(robs, 'DDR_dim1', 'DDR_dim2', 'Pseudotime', '', FIGDIR/'Fig02C.pdf')

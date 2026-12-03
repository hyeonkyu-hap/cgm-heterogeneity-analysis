# Used by manuscript/response entries: Fig02F
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig02F | Phenotype composition along pseudotime
# Response: No verified counterpart
# Shared execution group: Fig02F (same run may contain DIFFERENT panels)
# Input keys: ref
# Edit / trace: session.trace("Fig02F")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig02F: Phenotype composition along pseudotime
원본 셀: [36]
필요 입력: ['ref']
상태: source_available


실행: Workbench의 session.run("Fig02F")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

plot_cluster_along_pseudotime(
        df=robs,
        pt_col="Pseudotime",
        cluster_col="clinical_cluster",
        order=cluster2_order,
        palette=cluster2_color_map,
        figdir=FIGDIR,
        prefix="REF_cluster_along_pseudotime_FIG2F",
        q=6,
        title_prefix="FINAL clinical_cluster_FIG2F"
    )

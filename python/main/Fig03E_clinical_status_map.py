# Used by manuscript/response entries: Fig03E
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig03E | CMC clinical glycemic status
# Response: No verified counterpart
# Shared execution group: Fig03E (same run may contain DIFFERENT panels)
# Input keys: ref, cmc
# Edit / trace: session.trace("Fig03E")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig03E: CMC clinical glycemic status
원본 셀: [55, 56]
필요 입력: ['ref', 'cmc']
상태: source_available


실행: Workbench의 session.run("Fig03E")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

# -----------------------------
# [12-12] DM_Type single plot on ref
# -----------------------------
plot_query_categorical_on_ref_single(
    ref_df=robs,
    query_df=qobs,
    feature="OGTT_DM_Type",
    query_name=PATIENT_NAME_TOTAL,
    figsize=(8, 6),
    fg_size=55,
    title=f"{PATIENT_NAME_TOTAL}: glycemic status on reference DDRTree",
    savepath=(
        Path(FIGDIR)
        / f"{PATIENT_NAME_TOTAL}_FINAL_NGT_preDM_DM_on_ref_FIG3D.png"
    )
)

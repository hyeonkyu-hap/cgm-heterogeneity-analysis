# Used by manuscript/response entries: Fig03B
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig03B | CMC projection on fixed REF
# Response: No verified counterpart
# Shared execution group: Fig03B (same run may contain DIFFERENT panels)
# Input keys: ref, cmc
# Edit / trace: session.trace("Fig03B")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig03B: CMC projection on fixed REF
원본 셀: [30, 32]
필요 입력: ['ref', 'cmc']
상태: source_available


실행: Workbench의 session.run("Fig03B")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

fig, ax = plot_reference_with_patient(
    ref,
    CMC_patient,
    use="snap",
    savepath=Path(FIGDIR) / f"{PATIENT_NAME_TOTAL}_FINAL_reference_with_patient_snap_FIG3B"
)

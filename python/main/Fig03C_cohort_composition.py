# Used by manuscript/response entries: Fig03C
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig03C | REF versus CMC phenotype composition
# Response: 1-2
# Shared execution group: revision:1-2 (same run may contain DIFFERENT panels)
# Input keys: ref, cmc
# Edit / trace: session.trace("Fig03C")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: Response01_02
"""Fig03C: REF versus CMC phenotype composition
원본: R/reviewer_1_2_medication_distribution.R; notebook31은 display-only 이전 후보
필요 입력: ['ref', 'cmc']
상태: source_available


실행: Workbench의 session.run("Fig03C")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

# 최종 PDF의 phenotype 색상/백분율 bar는 R 원본에서 찾았습니다.
# 실제 편집 위치:
# R/Fig03C_Sup05EF__Response01_02_medication_distribution.R
# section 11 및 Figure 1: phenotype composition
SESSION.run_revision("1-2")

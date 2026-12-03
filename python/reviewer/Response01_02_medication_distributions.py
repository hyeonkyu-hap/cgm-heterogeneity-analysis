# Used by manuscript/response entries: Response01_02
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Response01_02 | Medication distributions
# Response: 1-2
# Shared execution group: revision:1-2 (same run may contain DIFFERENT panels)
# Input keys: ref, cmc
# Edit / trace: session.trace("Response01_02")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Response01_02: Medication distributions
원본 셀: 별도 스크립트 / 아래 주석 참조
필요 입력: ['ref', 'cmc']
상태: source_available
계산 본문: engine/code/analyses 및 해당 R 파일; main/supp와 같은 분석은 한 번 실행하여 공유.

실행: Workbench의 session.run("Response01_02")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

SESSION.run_revision('1-2')

# SUP05EF_SHARED_DISPLAY_V1: exact same panel code as manuscript.
SESSION.run('Sup05E')
SESSION.run('Sup05F')

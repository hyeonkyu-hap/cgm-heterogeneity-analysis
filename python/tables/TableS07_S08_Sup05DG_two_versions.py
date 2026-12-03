# Used by manuscript/response entries: S7_S8_Sup05DG
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: S7_S8_Sup05DG | S7/S8 and S5D/G, descriptive and medication-included variants
# Response: 6-4
# Shared execution group: S7_S8_Sup05DG (same run may contain DIFFERENT panels)
# Input keys: cmc
# Edit / trace: session.trace("S7_S8_Sup05DG")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: TableS07, TableS08, Sup05D, Sup05G, Response06_04
"""S7_S8_Sup05DG: S7/S8 and S5D/G, descriptive and medication-included variants
원본 셀: 별도 스크립트 / 아래 주석 참조
필요 입력: ['cmc']
상태: checked_current_data
29-test/30-test 버전을 별도 출력. S7 요약값/P/q와 S5D/G의 연결을 동일 객체에서 계산.

실행: Workbench의 session.run("S7_S8_Sup05DG")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

import sys
bundle=PACKAGE_ROOT/'python/tables/s7_bundle'
sys.path.insert(0,str(bundle))
from prepare_two_versions import run
run(qobs,FIGDIR,individual=False)

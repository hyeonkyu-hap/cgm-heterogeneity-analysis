# Used by manuscript/response entries: Sup06ABC
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Sup06ABC | Adjusted 2D metabolic GAM surfaces
# Response: 4-10
# Shared execution group: revision:4-10 (same run may contain DIFFERENT panels)
# Input keys: ref, cmc
# Edit / trace: session.trace("Sup06ABC")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: Fig04EFG, Response04_10
"""Sup06ABC: Adjusted 2D metabolic GAM surfaces
원본 셀: 별도 스크립트 / 아래 주석 참조
필요 입력: ['ref', 'cmc']
상태: source_available
기존 R GAM. Fig6 natural cubic spline과 다른 분석. 중복 실행은 Session cache로 방지.

실행: Workbench의 session.run("Sup06ABC")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

SESSION.run_revision('4-10')
# All 4-10 component outputs are cached together by run_revision().

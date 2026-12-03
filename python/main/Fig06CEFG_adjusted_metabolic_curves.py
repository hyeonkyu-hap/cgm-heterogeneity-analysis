# Used by manuscript/response entries: Fig06CEFG
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig06CEFG | Adjusted metabolic spline curves and shared BH families
# Response: No verified counterpart
# Shared execution group: Fig06CEFG (same run may contain DIFFERENT panels)
# Input keys: cmc
# Edit / trace: session.trace("Fig06CEFG")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig06CEFG: Adjusted metabolic spline curves and shared BH families
원본 셀: 별도 스크립트 / 아래 주석 참조
필요 입력: ['cmc']
상태: reconstructed_checked
이 대화에서 C/F 기존값 대조한 재구성 코드. 전체모델/18검정은 함께 유지. E/G 그림 스타일은 동일 함수 확장으로 추가 확인 필요.

실행: Workbench의 session.run("Fig06CEFG")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

from main.fig06_metabolic_model import analyze, plot_panel
fits, statistics = analyze(qobs)
statistics.to_csv(FIGDIR/'Fig06_C_E_F_G_statistics.csv',index=False)
for panel in ['C','E','F','G']:
    plot_panel(panel,fits,statistics,FIGDIR)


(FIGDIR/'ANALYSIS_SCOPE.txt').write_text('Adjusted 3-df natural cubic splines; HC3 joint spline tests. Age, sex and BMI covariates; no medication adjustment. BH families: C=6; E/F/G=18. Stored insulin-user measurements retained.')

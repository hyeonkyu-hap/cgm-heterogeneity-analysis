# Used by manuscript/response entries: Fig03F
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig03F | CMC phenotype proportions by glycemic status
# Response: No verified counterpart
# Shared execution group: Fig03F (same run may contain DIFFERENT panels)
# Input keys: cmc
# Edit / trace: session.trace("Fig03F")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig03F: CMC phenotype proportions by glycemic status
원본 셀: [57, 59, 60, 61]
필요 입력: ['cmc']
상태: source_available
한 파일에 status별 지도도 함께 출력하는 원본 호출 유지.

실행: Workbench의 session.run("Fig03F")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

# -----------------------------
# [12-13] DM_Type split plot + stacked barplots
# -----------------------------
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

FIGDIR = Path(FIGDIR)
FIGDIR.mkdir(parents=True, exist_ok=True)

# -----------------------------
# 0) Use your predefined order / palette
# -----------------------------
dm_col = "OGTT_DM_Type"
branch_col = "mapped_clinical_cluster"

dm_order_use = qobs_dm_type_order.copy()
dm_palette_use = qobs_dm_type_palette.copy()
branch_order_use = cluster2_order.copy()
branch_palette_use = cluster2_color_map.copy()

# 실제 데이터에 존재하는 category만 유지하되, 순서는 기존 order 그대로
qobs[dm_col] = qobs[dm_col].astype(str)
qobs[branch_col] = qobs[branch_col].astype(str)

dm_order_use = [x for x in dm_order_use if x in qobs[dm_col].unique()]
branch_order_use = [x for x in branch_order_use if x in qobs[branch_col].unique()]

print("DM order:", dm_order_use)
print("Branch order:", branch_order_use)


# 원본 cell59: 원단위 분할표와 비율을 동일 객체에서 계산
# -----------------------------
# Branch x DM_Type
# 각 branch 안에 DM_Type이 얼마나 섞였는지
# -----------------------------
branch_dm_count = pd.crosstab(
    qobs[branch_col],
    qobs[dm_col],
    dropna=False
)

branch_dm_count = branch_dm_count.reindex(
    index=branch_order_use,
    columns=dm_order_use,
    fill_value=0
)

branch_dm_pct = branch_dm_count.div(
    branch_dm_count.sum(axis=1),
    axis=0
) * 100

# -----------------------------
# DM_Type x Branch
# 각 DM_Type이 어떤 branch에 분포하는지
# -----------------------------
dm_branch_count = pd.crosstab(
    qobs[dm_col],
    qobs[branch_col],
    dropna=False
)

dm_branch_count = dm_branch_count.reindex(
    index=dm_order_use,
    columns=branch_order_use,
    fill_value=0
)

dm_branch_pct = dm_branch_count.div(
    dm_branch_count.sum(axis=1),
    axis=0
) * 100

display(branch_dm_count)
display(branch_dm_pct.round(1))

display(dm_branch_count)
display(dm_branch_pct.round(1))

# 저장
branch_dm_count.to_csv(FIGDIR / f"{PATIENT_NAME_TOTAL}_branch_by_DM_Type_count.csv")
branch_dm_pct.to_csv(FIGDIR / f"{PATIENT_NAME_TOTAL}_branch_by_DM_Type_percent.csv")

dm_branch_count.to_csv(FIGDIR / f"{PATIENT_NAME_TOTAL}_DM_Type_by_branch_count.csv")
dm_branch_pct.to_csv(FIGDIR / f"{PATIENT_NAME_TOTAL}_DM_Type_by_branch_percent.csv")

# 원본 cell61: DM status별 phenotype 구성
plot_stacked_bar_fixed(
    count_table=dm_branch_count,
    color_map=branch_palette_use,
    normalize=True,
    title=f"{PATIENT_NAME_TOTAL}: mapped branch composition by DM_Type",
    ylabel="Mapped branch composition (%)",
    figsize=(8, 5),
    rotation=90,
    legend_title="Mapped branch",
    savepath=FIGDIR / f"{PATIENT_NAME_TOTAL}_FINAL_DM_Type_branch_stacked_percent_Fig03F.pdf"
)
# Used by manuscript/response entries: Fig02A
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig02A | REF eA1c categories
# Response: No verified counterpart
# Shared execution group: Fig02A (same run may contain DIFFERENT panels)
# Input keys: ref
# Edit / trace: session.trace("Fig02A")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig02A: REF eA1c categories
원본 셀: [44]
필요 입력: ['ref']
상태: source_available


실행: Workbench의 session.run("Fig02A")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)

# ------------------------------------------------------------
# 3) REF scatter plot: all DM_Type together
# ------------------------------------------------------------
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

x_col = "DDR_dim1"
y_col = "DDR_dim2"

plot_df = ref_df.dropna(
    subset=[x_col, y_col, "DM_Type_from_eA1C"]
).copy()

plot_df["DM_Type_from_eA1C"] = pd.Categorical(
    plot_df["DM_Type_from_eA1C"],
    categories=dm_order_ref,
    ordered=True
)

# 현재 그림 객체를 명확히 fig에 할당
fig, ax = plt.subplots(figsize=(8, 5))

for dm in dm_order_ref:
    sub = plot_df[plot_df["DM_Type_from_eA1C"] == dm]

    ax.scatter(
        sub[x_col],
        sub[y_col],
        s=18,
        c=[dm_palette_use.get(dm, "gray")],
        alpha=0.75,
        edgecolors="black",
        linewidths=0.15,
        label=f"{dm} (n={len(sub)})"
    )

ax.set_xlabel("DDR_dim1")
ax.set_ylabel("DDR_dim2")
ax.set_title("REF: DM_Type classified by eA1C on DDRTree")

ax.legend(
    frameon=True,
    bbox_to_anchor=(1.02, 1),
    loc="upper left"
)

fig.tight_layout()

# 저장 경로
save_base = Path(FIGDIR) / "REF_DM_Type_from_eA1C_on_DDRTree_FIG2A"

# PDF
cgm_savefig(fig,
    save_base.with_suffix(".pdf"),
    bbox_inches="tight",
    facecolor="white",
    transparent=False
)

# TIFF
cgm_savefig(fig,
    save_base.with_suffix(".tiff"),
    dpi=600,
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
    pil_kwargs={"compression": "tiff_lzw"}
)

plt.show()
plt.close(fig)

print("Saved:")
print(save_base.with_suffix(".pdf"))
print(save_base.with_suffix(".tiff"))

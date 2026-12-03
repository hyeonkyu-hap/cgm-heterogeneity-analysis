# Used by manuscript/response entries: Fig07C
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig07C | Phenotype transition alluvial
# Response: No verified counterpart
# Shared execution group: Fig07C (same run may contain DIFFERENT panels)
# Input keys: followup
# Edit / trace: session.trace("Fig07C")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig07C: Phenotype transition alluvial
원본 셀: [157]
필요 입력: ['followup']
상태: source_available


실행: Workbench의 session.run("Fig07C")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)

# ============================================================
# 353) FU Fig7 - Clinical cluster Sankey/alluvial V1→V2→V3
# Show percentage instead of patient count
# Full replacement cell
# ============================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, Rectangle

# ------------------------------------------------------------
# 1) Cluster abbreviation + palette
# ------------------------------------------------------------
cluster_abbr_map = {
    "Stable_euglycemic": "SE",
    "Euglycemic_high-hyporisk": "EHHR",
    "Euglycemic_high-hypo-risk": "EHHR",
    "Euglycemic_high_hyporisk": "EHHR",
    "Mild_hyperglycemic": "MH",
    "Hyperglycemic_high-variability": "HHV",
    "Hyperglycemic_low-variability": "HLV",
    "SE": "SE",
    "EHHR": "EHHR",
    "EHHR": "EHHR",
    "MH": "MH",
    "HHV": "HHV",
    "HLV": "HLV",
}

CLUSTER_ORDER_ABBR = ["SE", "EHHR", "MH", "HHV", "HLV"]

if "branch_palette_use" in globals():
    raw_palette = branch_palette_use
elif "cluster2_color_map" in globals():
    raw_palette = cluster2_color_map
else:
    raw_palette = CLUSTER_COLORS

CLUSTER_COLORS_ABBR = {}
for k, v in raw_palette.items():
    CLUSTER_COLORS_ABBR[cluster_abbr_map.get(k, k)] = v

fallback_cluster_colors = dict(CGM_PHENOTYPE_COLORS)

for k, v in fallback_cluster_colors.items():
    CLUSTER_COLORS_ABBR.setdefault(k, v)

# ------------------------------------------------------------
# 2) Wide cluster table
# ------------------------------------------------------------
sankey_df = followup_obs_model[
    ["original_id", "visit_serial", "mapped_clinical_cluster"]
].dropna().copy()

sankey_df["visit_serial"] = sankey_df["visit_serial"].astype(str)

sankey_df["cluster_abbr"] = (
    sankey_df["mapped_clinical_cluster"]
    .astype(str)
    .map(cluster_abbr_map)
    .fillna(sankey_df["mapped_clinical_cluster"].astype(str))
)

cluster_wide_abbr = (
    sankey_df
    .pivot_table(
        index="original_id",
        columns="visit_serial",
        values="cluster_abbr",
        aggfunc="first"
    )
    .reindex(columns=VISIT_ORDER)
    .dropna()
)

display(cluster_wide_abbr.head())

# ------------------------------------------------------------
# 3) Node positions using percentage scale
# ------------------------------------------------------------
total_n = len(cluster_wide_abbr)
total_pct = 100.0

gap = 1.5  # percentage-point gap between nodes

node_pos = {}
node_count = {}
node_pct = {}

for visit in VISIT_ORDER:
    counts = (
        cluster_wide_abbr[visit]
        .value_counts()
        .reindex(CLUSTER_ORDER_ABBR)
        .fillna(0)
    )

    pcts = counts / total_n * 100

    node_pos[visit] = {}
    node_count[visit] = counts
    node_pct[visit] = pcts

    y_top = total_pct

    for cl in CLUSTER_ORDER_ABBR:
        h = pcts.loc[cl]

        if h <= 0:
            continue

        y1 = y_top
        y0 = y_top - h
        node_pos[visit][cl] = (y0, y1)
        y_top = y0 - gap

# ------------------------------------------------------------
# 4) Ribbon function
# ------------------------------------------------------------
def draw_ribbon(ax, x0, x1, y0_low, y0_high, y1_low, y1_high, color, alpha=0.42):
    c = 0.45 * (x1 - x0)

    verts = [
        (x0, y0_low),
        (x0 + c, y0_low),
        (x1 - c, y1_low),
        (x1, y1_low),
        (x1, y1_high),
        (x1 - c, y1_high),
        (x0 + c, y0_high),
        (x0, y0_high),
        (x0, y0_low),
    ]

    codes = [
        MplPath.MOVETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.LINETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CLOSEPOLY,
    ]

    patch = PathPatch(
        MplPath(verts, codes),
        facecolor=color,
        edgecolor="none",
        alpha=alpha,
        zorder=1
    )
    ax.add_patch(patch)

# ------------------------------------------------------------
# 5) Plot
# ------------------------------------------------------------
fig, ax = plt.subplots(figsize=(6.2, 5.0))

x_positions = {v: i for i, v in enumerate(VISIT_ORDER)}
bar_width = 0.14

# ribbons
for v0, v1 in zip(VISIT_ORDER[:-1], VISIT_ORDER[1:]):

    trans = (
        cluster_wide_abbr
        .groupby([v0, v1], observed=True)
        .size()
        .reset_index(name="count")
    )

    trans["pct"] = trans["count"] / total_n * 100

    trans[v0] = pd.Categorical(trans[v0], categories=CLUSTER_ORDER_ABBR, ordered=True)
    trans[v1] = pd.Categorical(trans[v1], categories=CLUSTER_ORDER_ABBR, ordered=True)
    trans = trans.sort_values([v0, v1])

    source_offset = {
        cl: node_pos[v0].get(cl, (0, 0))[0]
        for cl in CLUSTER_ORDER_ABBR
    }

    target_offset = {
        cl: node_pos[v1].get(cl, (0, 0))[0]
        for cl in CLUSTER_ORDER_ABBR
    }

    for _, row in trans.iterrows():
        source = row[v0]
        target = row[v1]
        pct = row["pct"]

        if pd.isna(source) or pd.isna(target) or pct <= 0:
            continue

        if source not in node_pos[v0] or target not in node_pos[v1]:
            continue

        y0_low = source_offset[source]
        y0_high = y0_low + pct
        source_offset[source] = y0_high

        y1_low = target_offset[target]
        y1_high = y1_low + pct
        target_offset[target] = y1_high

        draw_ribbon(
            ax=ax,
            x0=x_positions[v0] + bar_width / 2,
            x1=x_positions[v1] - bar_width / 2,
            y0_low=y0_low,
            y0_high=y0_high,
            y1_low=y1_low,
            y1_high=y1_high,
            color=CLUSTER_COLORS_ABBR.get(source, "lightgray"),
            alpha=0.42
        )

# nodes
for visit in VISIT_ORDER:
    x = x_positions[visit]

    for cl in CLUSTER_ORDER_ABBR:
        if cl not in node_pos[visit]:
            continue

        y0, y1 = node_pos[visit][cl]
        h = y1 - y0

        count = int(node_count[visit].loc[cl])
        pct = node_pct[visit].loc[cl]

        rect = Rectangle(
            (x - bar_width / 2, y0),
            bar_width,
            h,
            facecolor=CLUSTER_COLORS_ABBR.get(cl, "lightgray"),
            edgecolor="black",
            linewidth=0.8,
            zorder=3
        )
        ax.add_patch(rect)

        ax.text(
            x,
            (y0 + y1) / 2,
            f"{cl}\nN={count}\n({pct:.1f}%)",
            ha="center",
            va="center",
            fontsize=7,
            color="black",
            zorder=4
        )
        
ax.set_xlim(-0.35, len(VISIT_ORDER) - 0.65)
ax.set_ylim(-1, total_pct + 3)

ax.set_xticks([x_positions[v] for v in VISIT_ORDER])
ax.set_xticklabels(VISIT_ORDER, rotation=90)

ax.set_yticks([])
ax.set_xlabel("Visit")
ax.set_title("Clinical cluster transition across visits")

for spine in ["top", "right", "left"]:
    ax.spines[spine].set_visible(False)

fig.tight_layout()

# ------------------------------------------------------------
# 6) Save
# ------------------------------------------------------------
save_base = Path(FU_STYLE_FIGDIR) / "FU_Fig7_clinical_cluster_sankey_V1_V2_V3_percent"

cgm_savefig(fig,
    save_base.with_suffix(".pdf"),
    bbox_inches="tight",
    facecolor="white",
    transparent=False
)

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

# ------------------------------------------------------------
# 7) Transition tables: count and percent
# ------------------------------------------------------------
transition_v1_v2_count = pd.crosstab(
    cluster_wide_abbr["V1"],
    cluster_wide_abbr["V2"]
).reindex(
    index=CLUSTER_ORDER_ABBR,
    columns=CLUSTER_ORDER_ABBR,
    fill_value=0
)

transition_v2_v3_count = pd.crosstab(
    cluster_wide_abbr["V2"],
    cluster_wide_abbr["V3"]
).reindex(
    index=CLUSTER_ORDER_ABBR,
    columns=CLUSTER_ORDER_ABBR,
    fill_value=0
)

# 전체 n 대비 %
transition_v1_v2_pct_total = transition_v1_v2_count / total_n * 100
transition_v2_v3_pct_total = transition_v2_v3_count / total_n * 100

# source cluster 내 비율, row percent
transition_v1_v2_pct_row = transition_v1_v2_count.div(
    transition_v1_v2_count.sum(axis=1).replace(0, np.nan),
    axis=0
) * 100

transition_v2_v3_pct_row = transition_v2_v3_count.div(
    transition_v2_v3_count.sum(axis=1).replace(0, np.nan),
    axis=0
) * 100

display(transition_v1_v2_count)
display(transition_v1_v2_pct_total.round(1))
display(transition_v1_v2_pct_row.round(1))

display(transition_v2_v3_count)
display(transition_v2_v3_pct_total.round(1))
display(transition_v2_v3_pct_row.round(1))

transition_v1_v2_count.to_csv(FU_STYLE_FIGDIR / "FU_transition_V1_to_V2_count.csv")
transition_v2_v3_count.to_csv(FU_STYLE_FIGDIR / "FU_transition_V2_to_V3_count.csv")

transition_v1_v2_pct_total.round(3).to_csv(
    FU_STYLE_FIGDIR / "FU_transition_V1_to_V2_percent_total.csv"
)
transition_v2_v3_pct_total.round(3).to_csv(
    FU_STYLE_FIGDIR / "FU_transition_V2_to_V3_percent_total.csv"
)

transition_v1_v2_pct_row.round(3).to_csv(
    FU_STYLE_FIGDIR / "FU_transition_V1_to_V2_percent_row.csv"
)
transition_v2_v3_pct_row.round(3).to_csv(
    FU_STYLE_FIGDIR / "FU_transition_V2_to_V3_percent_row.csv"
)

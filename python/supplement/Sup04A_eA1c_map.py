# Used by manuscript/response entries: Sup04A
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Sup04A | Continuous eA1c map (Response 6-6)
# Response: 6-6
# Shared execution group: Sup04A (same run may contain DIFFERENT panels)
# Input keys: ref
# Edit / trace: session.trace("Sup04A")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# Sup04A: original Response 6-6 blocks 302/303.
# Drawing/statistical settings preserved; direct REF input, PDF/TIFF outputs.
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# Selected source blocks; executed through RevisionPipeline.
# Block numbers retain source provenance, not execution order across responses.

# %% SOURCE_BLOCK 302
# ============================================================
# Reviewer 6-6
# Continuous eA1C gradient on the REF DDRTree landscape
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable


# ------------------------------------------------------------
# Settings
# ------------------------------------------------------------

PROJECT_DIR = Path(
    "/CGM_PROJECT"
)

R66_FIGDIR = Path(OUTDIR)

R66_FIGDIR.mkdir(
    parents=True,
    exist_ok=True,
)

R66_FILENAME = (
    "Reviewer6_6_REF_DDRTree_continuous_eA1C_viridis"
)


# ------------------------------------------------------------
# Required object
# ------------------------------------------------------------

if "ref_df" not in globals():
    raise NameError(
        "ref_df is missing. Run the REF trajectory pipeline first."
    )

if "robs" not in globals():
    raise NameError(
        "robs is missing. Run the REF trajectory pipeline first."
    )


# ------------------------------------------------------------
# Construct plotting dataframe
# ------------------------------------------------------------

# ref_df에 좌표가 이미 있는 경우
if {
    "DDR_dim1",
    "DDR_dim2",
    "eA1C",
}.issubset(ref_df.columns):

    r66_plot_df = ref_df[[
        "id",
        "DDR_dim1",
        "DDR_dim2",
        "eA1C",
    ]].copy()


# ref_df에는 eA1C만 있고 robs에 DDRTree 좌표가 있는 경우
else:

    required_ref_columns = [
        "id",
        "eA1C",
    ]

    missing_ref_columns = [
        column
        for column in required_ref_columns
        if column not in ref_df.columns
    ]

    if missing_ref_columns:
        raise KeyError(
            f"Missing ref_df columns: {missing_ref_columns}"
        )

    required_robs_columns = [
        "id",
        "DDR_dim1",
        "DDR_dim2",
    ]

    missing_robs_columns = [
        column
        for column in required_robs_columns
        if column not in robs.columns
    ]

    if missing_robs_columns:
        raise KeyError(
            f"Missing robs columns: {missing_robs_columns}"
        )

    r66_plot_df = (
        robs[[
            "id",
            "DDR_dim1",
            "DDR_dim2",
        ]]
        .merge(
            ref_df[[
                "id",
                "eA1C",
            ]],
            on="id",
            how="left",
            validate="one_to_one",
        )
    )


# ------------------------------------------------------------
# Numeric conversion and validation
# ------------------------------------------------------------

numeric_columns = [
    "DDR_dim1",
    "DDR_dim2",
    "eA1C",
]

for column in numeric_columns:

    r66_plot_df[column] = pd.to_numeric(
        r66_plot_df[column],
        errors="coerce",
    )


n_total = len(r66_plot_df)

n_missing_ea1c = (
    r66_plot_df["eA1C"]
    .isna()
    .sum()
)

n_missing_coordinates = (
    r66_plot_df[[
        "DDR_dim1",
        "DDR_dim2",
    ]]
    .isna()
    .any(axis=1)
    .sum()
)


print("Total REF observations:", n_total)
print("Missing eA1C:", n_missing_ea1c)
print(
    "Missing DDRTree coordinates:",
    n_missing_coordinates,
)


# 그림에는 좌표와 eA1C가 모두 있는 대상자만 사용
r66_plot_df = (
    r66_plot_df
    .dropna(
        subset=[
            "DDR_dim1",
            "DDR_dim2",
            "eA1C",
        ]
    )
    .copy()
)


if r66_plot_df.empty:
    raise ValueError(
        "No valid REF observations are available for plotting."
    )


print(
    "Observations included in figure:",
    len(r66_plot_df),
)

print("\neA1C distribution:")
display(
    r66_plot_df[
        "eA1C"
    ].describe(
        percentiles=[
            0.01,
            0.05,
            0.25,
            0.50,
            0.75,
            0.95,
            0.99,
        ]
    )
)

# %% SOURCE_BLOCK 303
# ============================================================
# Reviewer 6-6
# Continuous eA1C map with percentile-clipped color scale
# ============================================================

from matplotlib.colors import Normalize


# 점 표시 순서에 따른 편향 방지
r66_plot_df = (
    r66_plot_df
    .sample(
        frac=1,
        random_state=20260908,
    )
    .reset_index(drop=True)
)


# ------------------------------------------------------------
# Color normalization:
# 모든 점은 유지하고 색상 범위만 5th–95th percentile로 제한
# ------------------------------------------------------------

EA1C_COLOR_LOWER_PERCENTILE = 0.05
EA1C_COLOR_UPPER_PERCENTILE = 0.95

ea1c_color_min = r66_plot_df[
    "eA1C"
].quantile(
    EA1C_COLOR_LOWER_PERCENTILE
)

ea1c_color_max = r66_plot_df[
    "eA1C"
].quantile(
    EA1C_COLOR_UPPER_PERCENTILE
)


print(
    "Color scale minimum "
    f"(5th percentile): {ea1c_color_min:.2f}%"
)

print(
    "Color scale maximum "
    f"(95th percentile): {ea1c_color_max:.2f}%"
)

print(
    "Observations below color range:",
    int(
        (
            r66_plot_df["eA1C"]
            < ea1c_color_min
        ).sum()
    ),
)

print(
    "Observations above color range:",
    int(
        (
            r66_plot_df["eA1C"]
            > ea1c_color_max
        ).sum()
    ),
)


color_norm = Normalize(
    vmin=ea1c_color_min,
    vmax=ea1c_color_max,
    clip=True,
)

viridis_cmap = plt.get_cmap(
    "viridis"
)


# ------------------------------------------------------------
# Draw figure
# ------------------------------------------------------------

fig, ax = plt.subplots(
    figsize=(7.2, 6.2)
)


scatter = ax.scatter(
    r66_plot_df["DDR_dim1"],
    r66_plot_df["DDR_dim2"],
    c=r66_plot_df["eA1C"],
    cmap=viridis_cmap,
    norm=color_norm,
    s=14,
    alpha=0.88,
    edgecolors="black",
    linewidths=0.20,
    rasterized=True,
    zorder=3,
)


# ------------------------------------------------------------
# Colorbar
# extend="both": 색상 범위 밖 값이 있음을 양끝 삼각형으로 표시
# ------------------------------------------------------------

colorbar = fig.colorbar(
    scatter,
    ax=ax,
    fraction=0.046,
    pad=0.04,
    extend="both",
)

colorbar.set_label(
    "eA1C (%)",
    fontsize=10,
)

colorbar.ax.tick_params(
    labelsize=8,
)


# 임상적으로 중요한 cut-off를 colorbar에 tick으로 포함
current_ticks = list(
    colorbar.get_ticks()
)

additional_ticks = [
    5.7,
    6.5,
]

colorbar_ticks = sorted({
    tick
    for tick in (
        current_ticks
        + additional_ticks
    )
    if (
        ea1c_color_min
        <= tick
        <= ea1c_color_max
    )
})

colorbar.set_ticks(
    colorbar_ticks
)


# ------------------------------------------------------------
# Axis formatting
# ------------------------------------------------------------

ax.set_xlabel(
    "DDR dim1",
    fontsize=10,
)

ax.set_ylabel(
    "DDR dim2",
    fontsize=10,
)

ax.set_title(
    "Continuous eA1C distribution across the glycemic landscape",
    fontsize=11,
)

ax.tick_params(
    axis="both",
    labelsize=8,
)

ax.grid(
    True,
    color="#D0D0D0",
    linewidth=0.8,
)

ax.set_axisbelow(True)

for spine in ax.spines.values():
    spine.set_linewidth(1.1)
    spine.set_color("#333333")


fig.tight_layout()


# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

save_base = R66_FIGDIR / "Sup04A_REF_eA1C_P05_P95"


cgm_savefig(fig,
    save_base.with_suffix(".pdf"),
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
)

cgm_savefig(fig,
    save_base.with_suffix(".tiff"),
    dpi=600,
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
    pil_kwargs={
        "compression": "tiff_lzw",
    },
)



plt.show()
plt.close(fig)

print("Saved:", save_base)

# Used by manuscript/response entries: Sup10BD
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Sup10BD | HbA1c-only sensitivity
# Response: No verified counterpart
# Shared execution group: Sup10BD (same run may contain DIFFERENT panels)
# Input keys: followup, credo_ogtt
# Edit / trace: session.trace("Sup10BD")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Sup10BD: HbA1c-only sensitivity
원본 셀: [168, 170, 171]
필요 입력: ['followup', 'credo_ogtt']
상태: needs_method_review
ogtt_v5_wide 및 FU helper 필요. exact sign-permutation/Holm 최신 구현 대조 전 실행 보류.

실행: Workbench의 session.run("Sup10BD")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)

_required_source_context = ['ogtt_v5_wide', 'hba1c_col', 'beta_fu']
_missing_context = [name for name in _required_source_context if name not in globals()]
if _missing_context:
    raise RuntimeError("원본 전처리/모델 객체 연결이 필요합니다: " + ", ".join(_missing_context) + "; docs/OWNER_AND_MISSING_CHECKLIST.md 참조")


# ============================================================
# 355-HbA1c only) FU Remission definition from 12wk / Visit 5 HbA1c
# Remission = HbA1c < 6.5
# ============================================================

remission_hba1c_base = ogtt_v5_wide.copy()
remission_hba1c_base["original_id"] = remission_hba1c_base["id"].astype(str)

# hba1c_col은 기존에 정의되어 있다고 가정
required_cols = [hba1c_col]
missing_cols = [c for c in required_cols if c not in remission_hba1c_base.columns]
if len(missing_cols) > 0:
    raise ValueError(f"Missing columns in ogtt_v5_wide: {missing_cols}")

remission_hba1c_base[hba1c_col] = pd.to_numeric(
    remission_hba1c_base[hba1c_col],
    errors="coerce"
)

# ------------------------------------------------------------
# HbA1c-only remission criterion
# Remission = HbA1c < 6.5
# ------------------------------------------------------------
remission_hba1c_base["Remission_HbA1c_calc"] = (
    remission_hba1c_base[hba1c_col] < 6.5
)

remission_hba1c_base["Remission_HbA1c_label"] = np.where(
    remission_hba1c_base["Remission_HbA1c_calc"],
    "Remission",
    "Non-remission"
)

# ------------------------------------------------------------
# Export
# ------------------------------------------------------------
remission_hba1c_df = remission_hba1c_base[
    [
        "original_id",
        hba1c_col,
        "Remission_HbA1c_calc",
        "Remission_HbA1c_label",
    ]
].copy()

display(remission_hba1c_df.head())

print("[HbA1c-only remission]")
display(remission_hba1c_df["Remission_HbA1c_label"].value_counts(dropna=False))

remission_hba1c_df.to_csv(
    FU_STYLE_FIGDIR / "FU_remission_definition_12wk_HbA1c_only.csv",
    index=False
)

# ------------------------------------------------------------
# beta_fu에도 HbA1c-only remission label 붙이기
# ------------------------------------------------------------
drop_cols = [
    "Remission_HbA1c_calc",
    "Remission_HbA1c_label"
]
beta_fu = beta_fu.drop(
    columns=[c for c in drop_cols if c in beta_fu.columns],
    errors="ignore"
)

beta_fu = beta_fu.merge(
    remission_hba1c_df[
        [
            "original_id",
            "Remission_HbA1c_calc",
            "Remission_HbA1c_label",
        ]
    ],
    on="original_id",
    how="left"
)

display(
    beta_fu[
        [
            "original_id",
            "visit_serial",
            "Remission_HbA1c_calc",
            "Remission_HbA1c_label",
        ]
    ]
    .drop_duplicates()
    .head()
)
# ============================================================
# 357) FU Fig10 - Clinical cluster proportion by visit
# stratified by remission status
# ID harmonized version
# ============================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

fu_rem_plot = followup_obs_model.copy()

# ID harmonization
fu_rem_plot["merge_id"] = (
    fu_rem_plot["original_id"]
    .astype(str)
    .str.replace("K", "", regex=False)
    .str.lstrip("0")
)

remission_merge = remission_hba1c_df.copy()
remission_merge["merge_id"] = (
    remission_merge["original_id"]
    .astype(str)
    .str.replace("K", "", regex=False)
    .str.lstrip("0")
)

fu_rem_plot = fu_rem_plot.merge(
    remission_merge[["merge_id", "Remission_HbA1c_calc"]].drop_duplicates(),
    on="merge_id",
    how="left"
)

print("Remission label check:")
display(fu_rem_plot["Remission_HbA1c_calc"].value_counts(dropna=False))

fu_rem_plot["cluster_abbr"] = (
    fu_rem_plot["mapped_clinical_cluster"]
    .astype(str)
    .map(cluster_abbr_map)
    .fillna(fu_rem_plot["mapped_clinical_cluster"].astype(str))
)

fu_rem_plot["cluster_abbr"] = pd.Categorical(
    fu_rem_plot["cluster_abbr"],
    categories=CLUSTER_ORDER_ABBR,
    ordered=True
)

group_info = {
    True: "Remission",
    False: "Non-remission",
}

fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.4), sharey=True)

count_tables = {}

for ax, rem_status in zip(axes, [True, False]):

    sub = fu_rem_plot[fu_rem_plot["Remission_HbA1c_calc"] == rem_status].copy()

    count_table = pd.crosstab(
        sub["visit_serial"].astype(str),
        sub["cluster_abbr"]
    ).reindex(
        index=VISIT_ORDER,
        columns=CLUSTER_ORDER_ABBR,
        fill_value=0
    )

    count_tables[group_info[rem_status]] = count_table

    plot_df = count_table.div(
        count_table.sum(axis=1).replace(0, np.nan),
        axis=0
    ) * 100

    bottom = np.zeros(plot_df.shape[0])

    for cl in CLUSTER_ORDER_ABBR:
        vals = plot_df[cl].fillna(0).values

        ax.bar(
            plot_df.index.astype(str),
            vals,
            bottom=bottom,
            color=CLUSTER_COLORS_ABBR.get(cl, "lightgray"),
            edgecolor="black",
            linewidth=0.6,
            label=cl,
        )
        bottom += vals

    ax.set_title(f"{group_info[rem_status]} (n={sub['merge_id'].nunique()})")
    ax.set_xlabel("Visit")
    ax.set_xticks(np.arange(len(VISIT_ORDER)))
    ax.set_xticklabels(VISIT_ORDER, rotation=90)
    ax.set_ylabel("Proportion (%)")
    fu_format_ax(ax)

axes[1].legend(
    title="Clinical cluster",
    frameon=False,
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    fontsize=7,
    title_fontsize=8,
)

fig.tight_layout()

for name, table in count_tables.items():
    table.to_csv(FU_STYLE_FIGDIR / f"FU_cluster_count_by_visit_{name}.csv")
    display(name)
    display(table)

save_base = Path(FU_STYLE_FIGDIR) / "FU_Fig10_cluster_proportion_by_visit_remission_stratified"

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
# ============================================================
# 359) FU Fig12 - Paired mapped pseudotime by visit
# stratified by remission status
# original style: visit-colored points + black lines
# ============================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.stats import wilcoxon

pt_rem_df = followup_obs_model.copy()

pt_rem_df["merge_id"] = (
    pt_rem_df["original_id"]
    .astype(str)
    .str.replace("K", "", regex=False)
    .str.lstrip("0")
)

remission_merge = remission_hba1c_df.copy()
remission_merge["merge_id"] = (
    remission_merge["original_id"]
    .astype(str)
    .str.replace("K", "", regex=False)
    .str.lstrip("0")
)

pt_rem_df = pt_rem_df.merge(
    remission_merge[["merge_id", "Remission_HbA1c_calc"]].drop_duplicates(),
    on="merge_id",
    how="left"
)

fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.6), sharey=True)

xpos = {v: i for i, v in enumerate(VISIT_ORDER)}

group_info = {
    True: "Remission",
    False: "Non-remission",
}

stat_rows = []

for ax, rem_status in zip(axes, [True, False]):

    sub_all = pt_rem_df[pt_rem_df["Remission_HbA1c_calc"] == rem_status].copy()

    for pid, sub in sub_all.groupby("merge_id", observed=True):
        sub = sub.sort_values("visit_order")
        x = [xpos[v] for v in sub["visit_serial"].astype(str)]
        y = pd.to_numeric(sub["mapped_Pseudotime"], errors="coerce")

        ax.plot(
            x,
            y,
            color="black",
            linewidth=0.65,
            alpha=0.25,
            zorder=1
        )

    for visit in VISIT_ORDER:
        sub = sub_all[sub_all["visit_serial"].astype(str) == str(visit)].copy()

        x = np.repeat(xpos[visit], len(sub)) + np.random.normal(0, 0.035, len(sub))
        y = pd.to_numeric(sub["mapped_Pseudotime"], errors="coerce")

        ax.scatter(
            x,
            y,
            s=32,
            color=FU_VISIT_COLORS_USE.get(visit, "gray"),
            marker=FU_VISIT_MARKERS_USE.get(visit, "o"),
            edgecolors="black",
            linewidths=0.25,
            alpha=0.85,
            zorder=3,
        )

    med = (
        sub_all
        .groupby("visit_serial", observed=True)["mapped_Pseudotime"]
        .median()
        .reindex(VISIT_ORDER)
    )

    ax.plot(
        [xpos[v] for v in VISIT_ORDER],
        med.values,
        color="black",
        linewidth=1.6,
        marker="D",
        markersize=5,
        markerfacecolor="black",
        markeredgecolor="black",
        zorder=4,
    )

    wide = (
        sub_all
        .pivot(index="merge_id", columns="visit_serial", values="mapped_Pseudotime")
        .reindex(columns=VISIT_ORDER)
        .dropna()
    )

    if {"V1", "V3"}.issubset(wide.columns) and len(wide) >= 3:
        p = wilcoxon(wide["V1"], wide["V3"]).pvalue
        delta = wide["V3"] - wide["V1"]
    else:
        p = np.nan
        delta = pd.Series(dtype=float)

    stat_rows.append({
        "group": group_info[rem_status],
        "n": len(wide),
        "V1_median": wide["V1"].median() if "V1" in wide.columns else np.nan,
        "V3_median": wide["V3"].median() if "V3" in wide.columns else np.nan,
        "delta_V3_minus_V1_median": delta.median() if len(delta) > 0 else np.nan,
        "wilcoxon_p": p,
    })

    ax.text(
        0.03,
        0.97,
        f"P={format_pvalue(p)}",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7,
    )

    ax.set_xticks([xpos[v] for v in VISIT_ORDER])
    ax.set_xticklabels(VISIT_ORDER, rotation=90)
    ax.set_title(f"{group_info[rem_status]} (n={len(wide)})")
    ax.set_xlabel("Visit")
    ax.set_ylabel("Mapped pseudotime")
    fu_format_ax(ax)

fig.tight_layout()

stat_df = pd.DataFrame(stat_rows)
display(stat_df)

stat_df.to_csv(
    FU_STYLE_FIGDIR / "FU_remission_stratified_pseudotime_paired_stats.csv",
    index=False
)

save_base = Path(FU_STYLE_FIGDIR) / "FU_Fig12_paired_pseudotime_remission_stratified_original_style"

cgm_savefig(fig,save_base.with_suffix(".pdf"), bbox_inches="tight", facecolor="white", transparent=False)
cgm_savefig(fig,save_base.with_suffix(".tiff"), dpi=600, bbox_inches="tight", facecolor="white", transparent=False,
            pil_kwargs={"compression": "tiff_lzw"})

plt.show()
plt.close(fig)

print("Saved:")
print(save_base.with_suffix(".pdf"))
print(save_base.with_suffix(".tiff"))

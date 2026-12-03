# Used by manuscript/response entries: Sup10A
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Sup10A | Raw CGM paired profiles with original styling
# Response: No verified counterpart
# Shared execution group: Sup10A (same run may contain DIFFERENT panels)
# Input keys: followup, s10a_statistics
# Edit / trace: session.trace("Sup10A")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Sup10A: Raw CGM paired profiles with original styling
원본 셀: [431, 432]
필요 입력: ['followup', 's10a_statistics']
상태: missing_statistics_source
원자료별 paired 통계와 n·중앙값 검증 포함. stats10a를 생성한 exact sign-permutation 코드는 첨부에서 미발견.

실행: Workbench의 session.run("Sup10A")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)

s10a_raw=followup_obs_model.copy()
# S10A_EXACT_RECOMPUTE_V1
from common.verified_followup import audit_archive, raw_statistics, verify_raw_statistics
audit_archive(s10a_raw, SESSION, FIGDIR, 'raw')
stats10a=raw_statistics(s10a_raw)
verify_raw_statistics(stats10a, SESSION, FIGDIR)
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from IPython.display import display

OUT10 = FIGDIR
OUT10.mkdir(parents=True, exist_ok=True)

if "s10a_raw" not in globals() or "stats10a" not in globals():
    raise NameError(
        "앞서 제공한 S10A 원단위 분석 코드를 먼저 실행해 "
        "s10a_raw와 stats10a를 생성하세요."
    )

VISITS10 = ["V1", "V2", "V3"]
METRICS10 = {
    "TIR": "70_to_180",
    "TITR": "TITR",
    "TAR": "above_180",
    "HBGI": "hbgi",
    "TBR": "below_70",
    "LBGI": "lbgi",
    "CV": "cv_glu",
    "MAGE": "mage",
}

# 첨부한 기존 그림의 방문별 색상·모양
COLORS10 = [CGM_VISIT_COLORS[v] for v in ["V1", "V2", "V3"]]
MARKERS10 = [CGM_VISIT_MARKERS[v] for v in ["V1", "V2", "V3"]]

df10 = s10a_raw.copy()
required10 = ["original_id", "visit_serial", *METRICS10.values()]
missing10 = [c for c in required10 if c not in df10.columns]
if missing10:
    raise KeyError(f"필요한 열이 없습니다: {missing10}")

df10["original_id"] = df10["original_id"].astype("string").str.strip()
df10["visit_serial"] = df10["visit_serial"].astype("string").str.strip()

if df10["original_id"].isna().any():
    raise ValueError("original_id에 결측값이 있습니다.")
if not df10["visit_serial"].isin(VISITS10).all():
    raise ValueError("visit_serial은 V1/V2/V3여야 합니다.")
if df10.duplicated(["original_id", "visit_serial"]).any():
    raise ValueError("동일 ID·방문이 중복됩니다.")

for col in METRICS10.values():
    df10[col] = pd.to_numeric(df10[col], errors="raise").replace(
        [np.inf, -np.inf], np.nan
    )

stat10 = stats10a.set_index("metric")
if not set(METRICS10).issubset(stat10.index):
    raise ValueError("stats10a에 8개 지표의 통계가 모두 필요합니다.")

wide10 = {
    metric: df10.pivot(
        index="original_id",
        columns="visit_serial",
        values=col,
    ).reindex(columns=VISITS10)
    for metric, col in METRICS10.items()
}

# 현재 원자료와 통계표의 paired n·중앙값이 일치하는지 확인
for metric, wide in wide10.items():
    paired = wide.dropna(subset=["V1", "V3"])
    row = stat10.loc[metric]

    if len(paired) != int(row["n_pairs"]):
        raise ValueError(f"{metric}: 현재 입력과 통계표의 paired n이 다릅니다.")

    for visit in ["V1", "V3"]:
        if not np.isclose(
            paired[visit].median(),
            row[f"{visit}_median_paired"],
        ):
            raise ValueError(
                f"{metric}: 현재 입력과 통계표의 {visit} 중앙값이 다릅니다."
            )

def stat_label10(value):
    # 기존 그림처럼 소수점 세 자리
    # 매우 작은 값만 0.000 대신 <0.001로 표시
    return "<0.001" if value < 0.0005 else f"={value:.3f}"

def draw_original_s10a(ax, metric, show_xlabels=True):
    wide = wide10[metric]
    x = np.arange(3)
    row = stat10.loc[metric]

    # 개인별 연결선
    for _, participant in wide.iterrows():
        y = participant.to_numpy(dtype=float)
        valid = np.isfinite(y)
        ax.plot(
            x[valid], y[valid],
            color="#AAAAAA",
            linewidth=1.0,
            alpha=0.85,
            zorder=1,
        )

    # 방문별 점
    for j, visit in enumerate(VISITS10):
        values = wide[visit].dropna().to_numpy()
        ax.scatter(
            np.full(len(values), j),
            values,
            s=15,
            marker=MARKERS10[j],
            facecolors=COLORS10[j],
            edgecolors="#555555",
            linewidths=0.45,
            alpha=0.95,
            zorder=2,
            rasterized=True,
        )

    # 기존 그림처럼 검은 마름모 + 중앙값 연결선
    medians = wide.median(axis=0).to_numpy(dtype=float)
    ax.plot(
        x, medians,
        color="black",
        linewidth=3.0,
        marker="D",
        markersize=5,
        markerfacecolor="black",
        markeredgecolor="black",
        zorder=4,
    )

    annotation = (
        f"V1–V3: p{stat_label10(float(row['P']))}\n"
        f"BH q{stat_label10(float(row['BH_q']))}; "
        f"paired n={int(row['n_pairs'])}"
    )
    ax.text(
        0.02, 0.99,
        annotation,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=9,
        linespacing=1.0,
        zorder=5,
    )

    values = wide.to_numpy(dtype=float)
    values = values[np.isfinite(values)]
    lo, hi = values.min(), values.max()
    span = hi - lo if hi > lo else max(abs(hi), 1.0)

    # 원단위 값에 맞게 범위만 자동 조정
    if metric in ["TIR", "TITR"]:
        ax.set_ylim(-8, 125)
        ax.set_yticks([0, 25, 50, 75, 100])
    else:
        ax.set_ylim(lo - 0.08 * span, hi + 0.25 * span)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))

    ax.set_xlim(-0.1, 2.1)
    ax.set_xticks(x)
    ax.set_xticklabels(VISITS10)
    ax.tick_params(
        axis="x",
        labelbottom=show_xlabels,
        length=0,
        pad=8,
    )
    ax.tick_params(axis="y", length=0, pad=6)

    # 기존 그림처럼 별도 X/Y축 제목 없음
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_title(metric, fontsize=10, pad=8)
    ax.set_box_aspect(1.12)

    ax.set_axisbelow(True)
    ax.grid(True, color="#D9D9D9", linewidth=1.4)

    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_visible(True)
        ax.spines[side].set_color("#CCCCCC")
        ax.spines[side].set_linewidth(2.5)

def save10(fig, name):
    for ext in ["pdf", "svg", "png", "tiff"]:
        kwargs = {
            "bbox_inches": "tight",
            "pad_inches": 0.08,
            "facecolor": "white",
            "dpi": 600 if ext == "tiff" else 350,
        }
        if ext == "tiff":
            kwargs["pil_kwargs"] = {"compression": "tiff_lzw"}
        cgm_savefig(fig,OUT10 / f"{name}.{ext}", **kwargs)

with plt.rc_context({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
}):
    fig, axes = plt.subplots(2, 4, figsize=(11, 5.8))
    fig.subplots_adjust(
        left=0.08, right=0.99,
        bottom=0.10, top=0.92,
        wspace=0.48, hspace=0.30,
    )

    for i, (ax, metric) in enumerate(zip(axes.flat, METRICS10)):
        draw_original_s10a(ax, metric, show_xlabels=(i >= 4))

    fig.text(0.01, 0.97, "A", fontsize=12, fontweight="bold")
    save10(fig, "Sup10A_all8_raw_original_style")
    plt.close(fig)
    plt.close(fig)

    for metric in METRICS10:
        fig, ax = plt.subplots(figsize=(3.2, 3.6))
        draw_original_s10a(ax, metric, show_xlabels=True)
        fig.tight_layout()
        save10(fig, f"Sup10A_{metric}_raw_original_style")
        plt.close(fig)

stats10a.to_csv(
    OUT10 / "Sup10A_raw_paired_statistics_BH8.csv",
    index=False,
)
df10[required10].to_csv(
    OUT10 / "Sup10A_raw_plot_data.csv",
    index=False,
)

display(stats10a[["metric", "n_pairs", "P", "BH_q"]])
print("저장 완료:", OUT10)

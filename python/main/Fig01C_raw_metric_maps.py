# Used by manuscript/response entries: Fig01C
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig01C | REF raw metrics with log1p colour normalization
# Response: No verified counterpart
# Shared execution group: Fig01C (same run may contain DIFFERENT panels)
# Input keys: ref, ref_raw
# Edit / trace: session.trace("Fig01C")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig01C: REF raw metrics with log1p colour normalization
원본 셀: [424]
필요 입력: ['ref', 'ref_raw']
상태: source_available
log1p는 색상 정규화에만 사용; 값/색상 막대는 원단위. percentile_ranges를 여기서 수정.

실행: Workbench의 session.run("Fig01C")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from matplotlib.colors import Normalize, FuncNorm
from matplotlib.ticker import MaxNLocator, FuncFormatter


# ============================================================
# 1. 설정
# ============================================================
RAW_PATH = SESSION.path("ref_raw")
OUT = FIGDIR
OUT.mkdir(parents=True, exist_ok=True)

# 지표별 색상 범위: 백분위수, 0–100
# 오른쪽 숫자를 낮추면 더 많은 점이 진한 빨간색으로 표시됩니다.
# 관측값을 제거하는 설정이 아닙니다.
percentile_ranges = {
    "TIR":  (5, 100),
    "TITR": (3, 100),
    "TAR":  (5, 95),
    "HBGI": (5, 95),
    "TBR":  (3, 98),
    "LBGI": (3, 99),
    "CV":   (5, 93),
    "MAGE": (5, 93),
}

# 색상만 log1p 정규화합니다.
# 데이터 자체와 색상 막대의 단위는 원단위를 유지합니다.
LOG_COLOR_METRICS = {
    "TAR", "HBGI", "TBR", "LBGI", "MAGE"
}

METRICS = {
    "TIR": (
        ["TIR", "70_to_180", "a70_to_180"],
        "TIR (%)",
    ),
    "TITR": (
        ["TITR"],
        "TITR (%)",
    ),
    "TAR": (
        ["TAR", "above_180"],
        "TAR (%)",
    ),
    "HBGI": (
        ["HBGI", "hbgi"],
        "HBGI",
    ),
    "TBR": (
        ["TBR", "below_70"],
        "TBR (%)",
    ),
    "LBGI": (
        ["LBGI", "lbgi"],
        "LBGI",
    ),
    "CV": (
        ["CV", "cv_glu"],
        "CV (%)",
    ),
    "MAGE": (
        ["MAGE", "mage"],
        "MAGE (mg/dL)",
    ),
}

CMAP = "coolwarm"
POINT_SIZE = 9
POINT_ALPHA = 1.0

GRID_COLOR = "#CCCCCC"
GRID_WIDTH = 1.2
SPINE_COLOR = "#C5C5C5"
SPINE_WIDTH = 1.5

# 색상 막대 끝을 사각형으로 표시합니다.
# 백분위 범위를 벗어난 값도 끝 색으로 표시됩니다.
COLORBAR_EXTEND = "neither"


# ============================================================
# 2. 보조 함수
# ============================================================
def clean_id(series):
    cleaned = (
        series.astype("string")
        .str.strip()
        .str.replace(r"\.0$", "", regex=True)
    )

    if cleaned.isna().any() or cleaned.eq("").any():
        raise ValueError("ID에 결측값 또는 빈 문자열이 있습니다.")

    return cleaned


def find_column(df, candidates):
    found = [column for column in candidates if column in df.columns]

    if not found:
        raise KeyError(f"필요한 열이 없습니다: {candidates}")

    first = found[0]
    first_values = pd.to_numeric(
        df[first], errors="raise"
    ).to_numpy(dtype=float)

    # 별칭 열이 여러 개 있으면 값이 동일한지 확인합니다.
    for other in found[1:]:
        other_values = pd.to_numeric(
            df[other], errors="raise"
        ).to_numpy(dtype=float)

        if not np.allclose(
            first_values,
            other_values,
            equal_nan=True,
        ):
            raise ValueError(
                f"별칭 열의 값이 서로 다릅니다: {found}\n"
                "METRICS에서 사용할 원자료 열 하나만 지정하세요."
            )

    return first


def padded_limits(values):
    lo = float(values.min())
    hi = float(values.max())
    margin = max((hi - lo) * 0.04, 0.01)

    return lo - margin, hi + margin


def format_colorbar_tick(value, position):
    if abs(value) < 1e-10:
        return "0"

    return f"{value:g}"


# ============================================================
# 3. 기존 REF 좌표 확인
# ============================================================
if "robs" not in globals():
    raise NameError(
        "현재 커널에 robs가 없습니다. "
        "기존 REF 좌표를 불러오는 셀을 먼저 실행하세요."
    )

required_columns = ["id", "DDR_dim1", "DDR_dim2"]

missing_columns = [
    column
    for column in required_columns
    if column not in robs.columns
]

if missing_columns:
    raise KeyError(
        f"robs에 필요한 열이 없습니다: {missing_columns}"
    )

coords = robs[required_columns].copy()
coords["id"] = clean_id(coords["id"])

if coords["id"].duplicated().any():
    raise ValueError("robs에 중복 ID가 있습니다.")

if len(coords) != 7671:
    raise ValueError(
        f"현재 robs는 {len(coords):,}명입니다. "
        "최종 REF 7,671명 객체인지 확인하세요."
    )

for column in ["DDR_dim1", "DDR_dim2"]:
    coords[column] = pd.to_numeric(
        coords[column], errors="raise"
    )

if not np.isfinite(
    coords[["DDR_dim1", "DDR_dim2"]].to_numpy(dtype=float)
).all():
    raise ValueError("REF 좌표에 결측값 또는 무한대가 있습니다.")


# ============================================================
# 4. 원자료를 ID로 연결
# ============================================================
if not RAW_PATH.is_file():
    raise FileNotFoundError(
        f"원자료 파일이 없습니다:\n{RAW_PATH}"
    )

raw = pd.read_csv(
    RAW_PATH,
    dtype={"id": "string"},
)

if "id" not in raw.columns:
    raise KeyError(
        "원자료에 id 열이 없습니다.\n"
        f"현재 열: {raw.columns.tolist()}"
    )

raw["id"] = clean_id(raw["id"])

# 최종 REF에 해당하는 원자료만 선택합니다.
raw = raw.loc[
    raw["id"].isin(coords["id"])
].copy()

if raw["id"].duplicated().any():
    raise ValueError("원자료에 동일 REF ID가 여러 행 있습니다.")

raw_values = pd.DataFrame({
    "id": raw["id"],
})

selected_columns = {}

for metric, (aliases, label) in METRICS.items():
    source_column = find_column(raw, aliases)
    selected_columns[metric] = source_column

    raw_values[metric] = (
        pd.to_numeric(
            raw[source_column],
            errors="raise",
        )
        .replace([np.inf, -np.inf], np.nan)
    )

data = coords.merge(
    raw_values,
    on="id",
    how="left",
    validate="one_to_one",
    indicator=True,
)

unmatched_ids = data.loc[
    data["_merge"].ne("both"),
    "id",
]

if len(unmatched_ids):
    raise ValueError(
        f"원자료와 연결되지 않은 REF ID: {len(unmatched_ids)}명\n"
        f"{unmatched_ids.tolist()}"
    )

data = data.drop(columns="_merge")


# ============================================================
# 5. 원자료 값 확인
# ============================================================
percentage_metrics = {"TIR", "TITR", "TAR", "TBR"}

for metric in METRICS:
    values = data[metric].dropna()

    if values.empty:
        raise ValueError(f"{metric}: 유효값이 없습니다.")

    if values.lt(0).any():
        raise ValueError(f"{metric}: 음수 값이 있습니다.")

    if metric in percentage_metrics and values.gt(100.01).any():
        raise ValueError(
            f"{metric}: 100%를 초과하는 값이 있습니다."
        )

range_complete = (
    data[["TIR", "TAR", "TBR"]]
    .notna()
    .all(axis=1)
)

if not range_complete.any():
    raise ValueError(
        "TIR, TAR, TBR을 함께 확인할 수 있는 행이 없습니다."
    )

range_total = data.loc[
    range_complete,
    ["TIR", "TAR", "TBR"],
].sum(axis=1)

if not np.allclose(
    range_total,
    100,
    atol=0.1,
    rtol=0,
):
    raise ValueError(
        "TIR + TAR + TBR 합이 100%와 다릅니다. "
        "선택한 파일이 원단위 자료인지 확인하세요."
    )

tight_complete = (
    data[["TIR", "TITR"]]
    .notna()
    .all(axis=1)
)

if (
    data.loc[tight_complete, "TITR"]
    > data.loc[tight_complete, "TIR"] + 0.1
).any():
    raise ValueError(
        "TITR이 TIR보다 큰 행이 있습니다. "
        "원자료 열을 확인하세요."
    )

print(f"연결된 REF 대상자: {len(data):,}명")
print("사용한 원자료 열:", selected_columns)


# ============================================================
# 6. 지표별 색상 범위 및 정규화
# ============================================================
XLIM = padded_limits(data["DDR_dim1"])
YLIM = padded_limits(data["DDR_dim2"])

scales = {}
scale_summary = []

for metric in METRICS:
    if metric not in percentile_ranges:
        raise KeyError(
            f"percentile_ranges에 {metric} 설정이 없습니다."
        )

    lower_percentile, upper_percentile = percentile_ranges[metric]

    if not (
        0 <= lower_percentile < upper_percentile <= 100
    ):
        raise ValueError(
            f"{metric}: 백분위 범위가 잘못되었습니다. "
            "0 <= 하한 < 상한 <= 100이어야 합니다."
        )

    values = data[metric].dropna()

    lo, hi = values.quantile([
        lower_percentile / 100,
        upper_percentile / 100,
    ]).to_numpy(dtype=float)

    if hi <= lo:
        raise ValueError(
            f"{metric}: 색상 범위의 하한과 상한이 같습니다. "
            "백분위 범위를 넓혀주세요."
        )

    if metric in LOG_COLOR_METRICS:
        norm = FuncNorm(
            (np.log1p, np.expm1),
            vmin=lo,
            vmax=hi,
            clip=True,
        )
        normalization = "log1p"
    else:
        norm = Normalize(
            vmin=lo,
            vmax=hi,
            clip=True,
        )
        normalization = "linear"

    scales[metric] = {
        "lo": lo,
        "hi": hi,
        "norm": norm,
        "normalization": normalization,
    }

    scale_summary.append({
        "metric": metric,
        "source_column": selected_columns[metric],
        "color_normalization": normalization,
        "lower_percentile": lower_percentile,
        "upper_percentile": upper_percentile,
        "n_plotted": int(values.size),
        "n_missing": int(data[metric].isna().sum()),
        "raw_min": float(values.min()),
        "raw_max": float(values.max()),
        "color_min_raw_units": lo,
        "color_max_raw_units": hi,
        "n_below_color_min": int(values.lt(lo).sum()),
        "n_above_color_max": int(values.gt(hi).sum()),
    })

    print(
        f"{metric:5s}: "
        f"P{lower_percentile}–P{upper_percentile}, "
        f"色".replace("色", "색상 범위 ")
        + f"{lo:.3f}–{hi:.3f}, "
        + f"{normalization}"
    )


# ============================================================
# 7. 패널 그리기
# ============================================================
def draw_panel(fig, ax, metric):
    label = METRICS[metric][1]
    metric_data = data.dropna(subset=[metric])

    lo = scales[metric]["lo"]
    hi = scales[metric]["hi"]
    norm = scales[metric]["norm"]

    points = ax.scatter(
        metric_data["DDR_dim1"],
        metric_data["DDR_dim2"],
        c=metric_data[metric],
        cmap=CMAP,
        norm=norm,
        s=POINT_SIZE,
        alpha=POINT_ALPHA,
        edgecolors="none",
        linewidths=0,
        rasterized=True,
        zorder=2,
    )

    ax.set(
        title=metric,
        xlabel="DDR dim 1",
        ylabel="DDR dim 2",
        xlim=XLIM,
        ylim=YLIM,
    )

    # 색상 막대를 제외한 좌표 영역을 정사각형으로 만듭니다.
    ax.set_box_aspect(1)

    ax.set_axisbelow(True)
    ax.grid(
        True,
        color=GRID_COLOR,
        linewidth=GRID_WIDTH,
    )

    ax.set_xticks([-1, 0, 1, 2])
    ax.set_yticks(np.arange(-1.0, 0.51, 0.25))

    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)

    for side in ["left", "bottom"]:
        ax.spines[side].set_visible(True)
        ax.spines[side].set_color(SPINE_COLOR)
        ax.spines[side].set_linewidth(SPINE_WIDTH)

    ax.tick_params(
        axis="both",
        length=0,
        pad=4,
        labelsize=9,
    )

    cbar = fig.colorbar(
        points,
        ax=ax,
        fraction=0.043,
        pad=0.035,
        shrink=0.91,
        extend=COLORBAR_EXTEND,
    )

    # 색상 정규화와 관계없이 눈금은 원단위로 표시합니다.
    # log1p 패널은 변환 공간에서 고르게 떨어진 위치를 사용합니다.
    if metric in LOG_COLOR_METRICS:
        transformed_ticks = np.linspace(
            np.log1p(lo),
            np.log1p(hi),
            5,
        )
        ticks = np.expm1(transformed_ticks)
        cbar.set_ticks(ticks)
        cbar.set_ticklabels([
            f"{value:.1f}" if hi >= 10 else f"{value:.2f}"
            for value in ticks
        ])
    else:
        ticks = MaxNLocator(nbins=5).tick_values(lo, hi)
        ticks = ticks[
            (ticks >= lo) & (ticks <= hi)
        ]
        cbar.set_ticks(ticks)
        cbar.ax.yaxis.set_major_formatter(
            FuncFormatter(format_colorbar_tick)
        )

    cbar.set_label(
        label,
        fontsize=8,
        labelpad=5,
    )

    cbar.ax.tick_params(
        labelsize=8,
        length=2,
        width=0.6,
        pad=2,
    )

    cbar.outline.set_edgecolor(SPINE_COLOR)
    cbar.outline.set_linewidth(1.0)

    return points


# ============================================================
# 8. 저장 함수
# ============================================================
def save_figure(fig, name):
    for extension in ["pdf", "svg", "png", "tiff"]:
        options = {
            "bbox_inches": "tight",
            "pad_inches": 0.06,
            "facecolor": "white",
            "transparent": False,
            "dpi": 600 if extension == "tiff" else 350,
        }

        if extension == "tiff":
            options["pil_kwargs"] = {
                "compression": "tiff_lzw",
            }

        cgm_savefig(fig,
            OUT / f"{name}.{extension}",
            **options,
        )


# ============================================================
# 9. 개별 8개 및 2 × 4 합본 생성
# ============================================================
with plt.rc_context():
    plt.rcdefaults()

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "axes.titlepad": 7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })

    # 개별 패널
    for metric in METRICS:
        fig, ax = plt.subplots(
            figsize=(4.0, 3.7),
            constrained_layout=True,
        )

        draw_panel(fig, ax, metric)

        save_figure(
            fig,
            f"Fig1C_{metric}_raw_logcolor",
        )

        plt.close(fig)

    # 전체 합본
    fig, axes = plt.subplots(
        2,
        4,
        figsize=(14.0, 6.7),
        constrained_layout=True,
    )

    for ax, metric in zip(axes.flat, METRICS):
        draw_panel(fig, ax, metric)
        ax.set_xlabel("")
        ax.set_ylabel("")

    fig.supxlabel(
        "DDR dim 1",
        fontsize=11,
    )

    fig.supylabel(
        "DDR dim 2",
        fontsize=11,
    )

    save_figure(
        fig,
        "Fig1C_all8_raw_logcolor",
    )

    plt.show()
    plt.close(fig)


# ============================================================
# 10. 사용한 원자료 및 색상 설정 저장
# ============================================================
pd.DataFrame(scale_summary).to_csv(
    OUT / "Fig1C_color_settings.csv",
    index=False,
)

data.to_csv(
    OUT / "Fig1C_plot_data_raw.csv",
    index=False,
)

print("\n저장 완료:", OUT)
print("형식: PDF / SVG / PNG / TIFF")
print("관측값은 제거하지 않았으며, 색상 범위만 제한했습니다.")

#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LinearRegression

parser = argparse.ArgumentParser(description="Response 4-4: dimensionality, metric correlation, and VIF diagnostics.")
parser.add_argument("ref_csv", type=Path, help="Authorized reference metric CSV")
parser.add_argument("output_dir", type=Path)
args = parser.parse_args()
REF_PATH = args.ref_csv
DROP_COLUMNS = ["id", "active_percent", "roc", "X0", "CVmean"]
CANONICAL_8 = ["above_180", "HBGI", "below_70", "LBGI",
               "a70_to_180", "TITR", "CV", "MAGE"]
CANONICAL_7 = [c for c in CANONICAL_8 if c != "a70_to_180"]
PAIRS = [
    ("TIR–TITR", "a70_to_180", "TITR", 0.911, 0.944),
    ("TAR–HBGI", "above_180", "HBGI", 0.939, 0.994),
    ("TBR–LBGI", "below_70", "LBGI", 0.895, 0.853),
    ("CV–MAGE", "CV", "MAGE", 0.826, 0.831),
]
EXPECTED_DIMENSIONS = {
    "38 metrics": {"rank":34, "effective_rank":4.4015, "PC80":3, "PC90":5, "PC95":8},
    "Canonical 8": {"rank":7, "effective_rank":2.9495, "PC80":2, "PC90":3, "PC95":3},
    "7 without TIR": {"rank":7, "effective_rank":3.0968, "PC80":2, "PC90":3, "PC95":4},
}
EXPECTED_VIF = {"above_180":22.18, "MAGE":9.81, "HBGI":9.60,
                "TITR":8.12, "below_70":6.24, "CV":5.98, "LBGI":3.56}


# In[ ]:


raw = pd.read_csv(REF_PATH)
metric_data = raw.drop(columns=DROP_COLUMNS).replace([np.inf, -np.inf], np.nan)
metric_data = metric_data.dropna(axis=1, how="all")  # all-NA grade
assert metric_data.shape[1] == 38, metric_data.columns.tolist()

print("Participants:", len(raw), "Metrics:", len(metric_data.columns))
print("Missing ADRR:", metric_data["ADRR"].isna().sum())
print("Nonfinite M_value converted to missing:", metric_data["M_value"].isna().sum())
closure = raw["a70_to_180"] + raw["above_180"] + raw["below_70"]
print("Max |TIR + TAR + TBR - 100|:", float((closure - 100).abs().max()))


# In[ ]:


raw = pd.read_csv(REF_PATH)
metric_data = raw.drop(columns=DROP_COLUMNS).replace([np.inf, -np.inf], np.nan)
metric_data = metric_data.dropna(axis=1, how="all")  # all-NA grade
assert metric_data.shape[1] == 38, metric_data.columns.tolist()

print("Participants:", len(raw), "Metrics:", len(metric_data.columns))
print("Missing ADRR:", metric_data["ADRR"].isna().sum())
print("Nonfinite M_value converted to missing:", metric_data["M_value"].isna().sum())
closure = raw["a70_to_180"] + raw["above_180"] + raw["below_70"]
print("Max |TIR + TAR + TBR - 100|:", float((closure - 100).abs().max()))


# In[ ]:


def dimension_summary(frame):
    clean = frame.apply(pd.to_numeric, errors="coerce").replace([np.inf,-np.inf],np.nan)
    clean = clean.fillna(clean.mean())
    if clean.isna().any().any():
        raise ValueError("An included metric is entirely missing")
    X = StandardScaler().fit_transform(clean)
    singular_values = np.linalg.svd(X, compute_uv=False)
    weights = singular_values**2 / np.sum(singular_values**2)
    positive = weights[weights > 0]
    eff_rank = float(np.exp(-np.sum(positive * np.log(positive))))
    cumulative = np.cumsum(weights)
    return {"rank":int(np.linalg.matrix_rank(X)),
            "effective_rank":eff_rank,
            "PC80":int(np.searchsorted(cumulative, .80) + 1),
            "PC90":int(np.searchsorted(cumulative, .90) + 1),
            "PC95":int(np.searchsorted(cumulative, .95) + 1)}

sets = {"38 metrics":metric_data,
        "Canonical 8":metric_data[CANONICAL_8],
        "7 without TIR":metric_data[CANONICAL_7]}
rows=[]
for name, frame in sets.items():
    observed = dimension_summary(frame)
    expected = EXPECTED_DIMENSIONS[name]
    row={"Feature set":name}
    for key in ("rank","effective_rank","PC80","PC90","PC95"):
        row[f"Earlier {key}"]=expected[key]
        row[f"REF {key}"]=observed[key]
    rows.append(row)
dimension_table=pd.DataFrame(rows)
print(dimension_table.round(4).to_string(index=False))


# In[ ]:


seven = metric_data[CANONICAL_7].fillna(metric_data[CANONICAL_7].mean())
X7 = StandardScaler().fit_transform(seven)
vif_rows=[]
for j, metric in enumerate(CANONICAL_7):
    predictor_matrix=np.delete(X7,j,axis=1)
    r2=LinearRegression().fit(predictor_matrix,X7[:,j]).score(predictor_matrix,X7[:,j])
    vif_rows.append({"Metric":metric, "Earlier VIF":EXPECTED_VIF[metric],
                     "REF VIF":float(1/(1-r2))})
vif_table=pd.DataFrame(vif_rows).sort_values("Earlier VIF",ascending=False)
print(vif_table.round(3).to_string(index=False))


# In[ ]:


import matplotlib.pyplot as plt
from PIL import Image

def draw_ref_comment_4_4(correlation_table, dimension_table, vif_table, n_ref):
    pairs = correlation_table[["Pair", "REF Pearson", "REF Spearman"]].rename(
        columns={"REF Pearson": "Pearson", "REF Spearman": "Spearman"}
    )
    dims = dimension_table[[
        "Feature set", "REF rank", "REF effective_rank", "REF PC80",
        "REF PC90", "REF PC95"
    ]].rename(columns={
        "REF rank": "Numerical rank", "REF effective_rank": "Effective rank",
        "REF PC80": "PCs for 80%", "REF PC90": "PCs for 90%",
        "REF PC95": "PCs for 95%"
    })
    vif = vif_table[["Metric", "REF VIF"]].rename(columns={"REF VIF": "VIF"}).copy()
    vif["Metric"] = vif["Metric"].replace({"above_180": "TAR", "below_70": "TBR"})
    vif = vif.sort_values("VIF", ascending=True)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
    fig = plt.figure(figsize=(13.5, 9.6), facecolor="white")
    grid = fig.add_gridspec(
        2, 2, height_ratios=[1.12, 1.0], width_ratios=[0.95, 1.17],
        hspace=0.38, wspace=0.16, left=0.075, right=0.97,
        top=0.88, bottom=0.105
    )
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[1, :])
    fig.suptitle("Redundancy and effective dimensionality of REF CGM metrics",
                 x=0.075, ha="left", y=0.965, fontsize=17, weight="bold")

    # A. Pairwise complete-observation correlations, calculated in cell 6.
    x = np.arange(len(pairs))
    width = 0.34
    for offset, name, color in [(-width / 2, "Pearson", "#1D5B8F"),
                                (width / 2, "Spearman", "#299A8C")]:
        bars = ax_a.bar(x + offset, pairs[name], width=width, color=color,
                        label=name, zorder=2)
        for bar, value in zip(bars, pairs[name]):
            ax_a.text(bar.get_x() + bar.get_width() / 2,
                      float(value) + 0.017, f"{value:.3f}",
                      ha="center", va="bottom", fontsize=8.5)
    ax_a.set_xticks(x, pairs["Pair"].str.replace("–", " / ", regex=False))
    ax_a.set_ylim(0, 1.22)
    ax_a.set_ylabel("Correlation coefficient")
    ax_a.set_title("A   Pairwise correlation in the canonical panel",
                   loc="left", weight="bold", fontsize=10.5)
    ax_a.legend(frameon=False, ncol=2, loc="upper left", bbox_to_anchor=(0, 0.99))
    ax_a.spines[["top", "right"]].set_visible(False)
    ax_a.grid(axis="y", alpha=0.18, zorder=0)

    # B. Rank, entropy-based effective rank, and PCA variance thresholds.
    ax_b.set_axis_off()
    ax_b.set_title("B   Standardized feature-set dimensions", loc="left",
                   weight="bold", fontsize=10.5)
    tab = ax_b.table(
        cellText=[
            [row["Feature set"], str(int(row["Numerical rank"])),
             f'{row["Effective rank"]:.4f}', str(int(row["PCs for 80%"])),
             str(int(row["PCs for 90%"])), str(int(row["PCs for 95%"]))]
            for _, row in dims.iterrows()
        ],
        colLabels=["Feature set", "Numerical\nrank", "Effective\nrank",
                   "PCs\n80%", "PCs\n90%", "PCs\n95%"],
        colWidths=[0.27, 0.16, 0.18, 0.13, 0.13, 0.13],
        cellLoc="center", colLoc="center", bbox=[0.0, 0.26, 1.0, 0.59]
    )
    tab.auto_set_font_size(False)
    tab.set_fontsize(9.3)
    for (row, col), cell in tab.get_celld().items():
        cell.set_edgecolor("#DDE3E9")
        cell.set_linewidth(0.7)
        if row == 0:
            cell.set_facecolor("#1E3859")
            cell.get_text().set_color("white")
            cell.get_text().set_weight("bold")
        else:
            cell.set_facecolor("#F1F5F9" if row == 2 else "#FFFFFF")
        if col == 0 and row > 0:
            cell.get_text().set_ha("left")
    ax_b.text(0.03, 0.11, "Exact relationship:  TIR + TAR + TBR = 100%",
              transform=ax_b.transAxes, fontsize=10.4, weight="bold",
              bbox={"boxstyle": "round,pad=0.35", "facecolor": "#EEF4FC",
                    "edgecolor": "#D1E0F4"})

    # C. Collinearity after removing TIR from the canonical eight metrics.
    colors = ["#CC4B37" if v > 10 else ("#DB8A28" if v >= 5 else "#52759D")
              for v in vif["VIF"]]
    bars = ax_c.barh(vif["Metric"], vif["VIF"], height=0.63,
                     color=colors, zorder=2)
    for bar, value in zip(bars, vif["VIF"]):
        ax_c.text(float(value) + 0.28,
                  bar.get_y() + bar.get_height() / 2,
                  f"{value:.2f}", va="center", fontsize=9.5)
    for threshold in (5, 10):
        ax_c.axvline(threshold, color="#8595A5", linestyle="--",
                     linewidth=0.9, zorder=1)
    ax_c.set_xlim(0, max(17, float(vif["VIF"].max()) * 1.25))
    ax_c.set_xlabel("Variance inflation factor")
    ax_c.set_title("C   Collinearity in the seven-feature set without TIR",
                   loc="left", weight="bold", fontsize=10.5)
    ax_c.spines[["top", "right"]].set_visible(False)
    ax_c.grid(axis="x", alpha=0.15, zorder=0)

    fig.text(0.075, 0.047,
             f"REF cohort (n = {n_ref:,}). TIR: 70–180 mg/dL; TITR: 70–140 mg/dL. "
             "VIFs use seven features after removing TIR.",
             fontsize=8.5, color="#4F5C68")
    fig.text(0.075, 0.025,
             "Dimension and VIF panels: mean imputation and per-metric "
             "standardization; correlations: pairwise complete observations.",
             fontsize=8.5, color="#4F5C68")
    return fig


fig = draw_ref_comment_4_4(correlation_table, dimension_table, vif_table, len(raw))


# In[ ]:


FIG_DIR = args.output_dir
FIG_DIR.mkdir(parents=True, exist_ok=True)
tiff_path = FIG_DIR / "Reviewer_4_4_REF_recalculated.tiff"
png_path = FIG_DIR / "Reviewer_4_4_REF_recalculated.png"

fig.savefig(str(tiff_path), format="tiff", dpi=300, bbox_inches="tight",
            facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
with Image.open(tiff_path) as im:
    im.convert("RGB").save(png_path, format="PNG")
with Image.open(png_path) as im:
    im.verify()
plt.close(fig)
print("Saved TIFF:", tiff_path)
print("Saved PNG:", png_path)


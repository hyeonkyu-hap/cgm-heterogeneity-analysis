from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
"""Reviewer 1-4: pseudotime associations for Models 1–3.

Run as one Jupyter cell after pipe.prepare(), or run with a populated `qobs`.
Uses the same rank-standardized OLS and HC3 inference as source cell_263.py.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm

if "pipe" in globals() and getattr(pipe, "prepared", False):
    df = pipe.cmc.copy()
    output_dir = Path(CONFIG.output) / "responses" / "1-4" / "figures"
elif "qobs" in globals():
    df = qobs.copy()
    output_dir = Path.cwd() / "Reviewer_1_4_figures"
else:
    raise RuntimeError("먼저 pipe.prepare()를 실행하거나 qobs를 생성하세요.")

output_dir.mkdir(parents=True, exist_ok=True)
PT = "mapped_Pseudotime"
OUTCOMES = [("IGI", "IGI"), ("DI", "DI"), ("Matsuda", "Matsuda index")]
MEDS = ["Metformin", "Dppiv", "SU", "SGLT2i", "TZD", "Insulin_Code_yes"]
required = [PT, "Age", "Sex", "BMI", *MEDS, *(name for name, _ in OUTCOMES)]
missing = sorted(set(required) - set(df.columns))
if missing:
    raise KeyError(f"입력 데이터에 없는 열: {missing}")

for col in [PT, "Age", "BMI", *(name for name, _ in OUTCOMES)]:
    df[col] = pd.to_numeric(df[col], errors="coerce")
# Source cell_263.py defines missing medication codes as zero before fitting.
for col in MEDS:
    df[col] = pd.to_numeric(df[col], errors="coerce")

def rank_z(series):
    r = series.rank(method="average")
    s = r.std(ddof=0)
    if not np.isfinite(s) or s == 0:
        raise ValueError("순위 표준화할 변수의 값이 모두 같습니다.")
    return (r - r.mean()) / s

model_names = ["Model 1: Unadjusted", "Model 2: Age, sex, BMI",
               "Model 3: + medications"]
model_colors = ["#777777", "#3977A7", "#D55E00"]
fig, axes = plt.subplots(3, 3, figsize=(14.2, 11.2), sharex="col",
                         constrained_layout=True)
stats = []
for j, (outcome, label) in enumerate(OUTCOMES):
    # Same complete cases for all three models for this outcome.
    use = df[[PT, outcome, "Age", "Sex", "BMI", *MEDS]].dropna().copy()
    if len(use) < 20:
        raise ValueError(f"{outcome}: 완전 사례가 20명 미만입니다 (n={len(use)}).")
    x = rank_z(use[PT]).rename("Pseudotime")
    y = rank_z(use[outcome])
    clinical = pd.DataFrame({"Age": rank_z(use["Age"]),
                             "BMI": rank_z(use["BMI"])}, index=use.index)
    clinical = pd.concat([clinical, pd.get_dummies(use["Sex"].astype(str),
                         prefix="Sex", drop_first=True, dtype=float)], axis=1)
    med = use[MEDS].loc[:, use[MEDS].nunique().gt(1)].astype(float)
    for i, (name, extras) in enumerate(zip(model_names,
                             [None, clinical, pd.concat([clinical, med], axis=1)])):
        X = x.to_frame() if extras is None else pd.concat([x, extras], axis=1)
        X = sm.add_constant(X.astype(float), has_constant="add")
        fit = ols_hc3(y.astype(float),X,"Reviewer1-4 model plot")
        beta = fit.params["Pseudotime"]
        ci = fit.conf_int().loc["Pseudotime"]
        # Added-variable display on the original shared pseudotime axis:
        # observed rank-z outcome after removing fitted non-pseudotime terms.
        adjusted_y = y - X.drop(columns=["Pseudotime"]).dot(
            fit.params.drop(index="Pseudotime"))
        ax = axes[i, j]
        ax.scatter(use[PT], adjusted_y, s=13, color=model_colors[i],
                   alpha=.34, edgecolors="none", rasterized=True)
        order = np.argsort(use[PT].to_numpy())
        line = beta * x.to_numpy()
        ax.plot(use[PT].to_numpy()[order], line[order],
                color=model_colors[i], linewidth=2.3)
        ax.axhline(0, color="0.75", linewidth=.7, zorder=0)
        ax.set_title(label if i == 0 else "", fontsize=11, fontweight="bold")
        if j == 0:
            ax.set_ylabel(name + "\nAdjusted rank-z outcome", fontsize=9)
        if i == 2:
            ax.set_xlabel("Mapped pseudotime (fixed reference)", fontsize=9)
        ax.text(.03, .97, f"n={len(use)}  β={beta:.2f}  "
                f"95% CI [{ci.iloc[0]:.2f}, {ci.iloc[1]:.2f}]\n"
                f"HC3 P={fit.pvalues['Pseudotime']:.3g}",
                transform=ax.transAxes, va="top", fontsize=8,
                bbox=dict(facecolor="white", alpha=.85, edgecolor="none"))
        ax.spines[["top", "right"]].set_visible(False)
        stats.append(dict(outcome=outcome, model=name, n=len(use), beta=beta,
                          ci_low=ci.iloc[0], ci_high=ci.iloc[1],
                          status=fit.adjustment_status,p=fit.pvalues["Pseudotime"]))
fig.suptitle("Pseudotime associations across Reviewer 1-4 models", fontsize=14)
stem = output_dir / "Reviewer_1_4_pseudotime_Models_1_to_3_IGI_DI_Matsuda"
cgm_savefig(fig,stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
cgm_savefig(fig,stem.with_suffix(".pdf"), bbox_inches="tight")
plt.show()
plt.close(fig)
pd.DataFrame(stats).to_csv(stem.with_suffix(".csv"), index=False)
print("Saved:", stem)

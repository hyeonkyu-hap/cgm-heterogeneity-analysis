# Used by manuscript/response entries: Response03_04
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Response03_04 | Statin use and LDL adjustment
# Response: No verified counterpart
# Shared execution group: Response03_04 (same run may contain DIFFERENT panels)
# Input keys: cmc
# Edit / trace: session.trace("Response03_04")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Response03_04: Statin use and LDL adjustment
원본 셀: 별도 스크립트 / 아래 주석 참조
필요 입력: ['ref', 'cmc']
상태: source_available
Code_availability/02_revision cell17. statin 0/1/2 코드 의미 보존.

실행: Workbench의 session.run("Response03_04")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

# ============================================================
# Comment 3-4 — Statin use and LDL differences in CMC-CGM
# 0: statin 사용 기록, 검사일과 사용 시점 차이 >3개월
# 1: 검사일과 사용 시점 차이 <=3개월
# 2: statin 사용 안 함
# ============================================================

# Uses the same current CMC snapshot as the manuscript; no unrelated 3-2 run.
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from scipy.stats import chi2_contingency
from IPython.display import display

INPUT = SESSION.path("cmc")
OUTPUT = Path(OUTDIR) / "tables"
OUTPUT.mkdir(parents=True, exist_ok=True)

df = qobs.copy(deep=True)

required = {
    "mapped_clinical_cluster", "LDL", "statin", "Age", "Sex", "BMI"
}
missing = sorted(required - set(df.columns))
if missing:
    raise KeyError(f"입력 파일에 필요한 열이 없습니다: {missing}")

id_col = "id" if "id" in df.columns else "ID"
if id_col not in df.columns:
    raise KeyError("id 또는 ID 열이 없습니다.")
if df[id_col].duplicated().any():
    raise ValueError(f"{id_col}에 중복값이 있습니다.")

phenotypes = ["SE", "EHHR", "MH", "HHV", "HLV"]
df["phenotype"] = (
    df["mapped_clinical_cluster"]
    .astype("string")
    .str.strip()
    .replace({"EHH": "EHHR"})
)
df = df[df["phenotype"].isin(phenotypes)].copy()

if len(df) != 832:
    raise ValueError(
        f"분석 행수가 832가 아닙니다: {len(df)}. "
        "입력 파일과 phenotype 열을 확인하세요."
    )

print("Phenotype별 인원:")
display(df["phenotype"].value_counts().reindex(phenotypes))

# 알 수 없는 문자를 숫자로 강제 변환하여 결측으로 숨기지 않습니다.
raw_statin = df["statin"].astype("string").str.strip()
df["statin_code"] = pd.to_numeric(raw_statin, errors="coerce")

unexpected = sorted(
    raw_statin[
        df["statin"].notna()
        & ~df["statin_code"].isin([0, 1, 2])
    ].dropna().unique().tolist()
)
if unexpected:
    raise ValueError(f"코드북에 없는 statin 값: {unexpected}")

print("Statin 코드별 인원:")
display(
    df["statin_code"]
    .value_counts(dropna=False)
    .rename_axis("statin_code")
    .reset_index(name="n")
)

for col in ["LDL", "Age", "BMI"]:
    df[col] = pd.to_numeric(df[col], errors="coerce")

df["Sex"] = df["Sex"].astype("string").str.strip()
df.loc[df["Sex"].isin(["", "<NA>", "nan", "None"]), "Sex"] = pd.NA

# ------------------------------------------------------------
# 1. Phenotype별 statin 분포와 LDL 기술통계
# ------------------------------------------------------------
summary_rows = []

for ph in phenotypes:
    sub = df[df["phenotype"] == ph]
    ldl = sub["LDL"].dropna()

    row = {
        "phenotype": ph,
        "total_n": len(sub),
        "statin_code0_more_than_3months_n":
            int((sub["statin_code"] == 0).sum()),
        "statin_code1_within_3months_n":
            int((sub["statin_code"] == 1).sum()),
        "statin_code2_no_use_n":
            int((sub["statin_code"] == 2).sum()),
        "statin_missing_n":
            int(sub["statin_code"].isna().sum()),
        "recent_statin_percent_among_1_or_2":
            100 * (sub["statin_code"] == 1).sum()
            / max(1, sub["statin_code"].isin([1, 2]).sum()),
        "LDL_n": len(ldl),
        "LDL_median": ldl.median(),
        "LDL_Q1": ldl.quantile(.25),
        "LDL_Q3": ldl.quantile(.75),
    }

    for code, label in [
        (0, "code0_more_than_3months"),
        (1, "code1_within_3months"),
        (2, "code2_no_use"),
    ]:
        values = sub.loc[
            sub["statin_code"] == code, "LDL"
        ].dropna()
        row[f"LDL_{label}_n"] = len(values)
        row[f"LDL_{label}_median"] = values.median()

    summary_rows.append(row)

summary = pd.DataFrame(summary_rows)
display(summary)
summary.to_csv(
    OUTPUT / "statin_and_LDL_by_phenotype.csv",
    index=False, encoding="utf-8-sig"
)

# 최근 사용자(1)와 비사용자(2)의 비율이
# 전체 phenotype에 걸쳐 다른지 기술적으로 확인
tab = pd.crosstab(
    df.loc[df["statin_code"].isin([1, 2]), "phenotype"],
    df.loc[df["statin_code"].isin([1, 2]), "statin_code"]
).reindex(index=phenotypes, columns=[1, 2], fill_value=0)

chi2, p_statin, dof, expected = chi2_contingency(tab)
print(f"Statin 1 vs 2 × phenotype: chi-square p={p_statin:.6g}")
display(tab)

# ------------------------------------------------------------
# 2. 동일 대상자에서 statin 보정 전후 LDL 대비
# ------------------------------------------------------------
comparisons = [
    ("SE", "EHHR"),
    ("SE", "MH"),
    ("HHV", "HLV"),
]

analysis_defs = {
    # code 0은 분석에서 제외
    "primary_code1_vs_code2": {
        1: 1,
        2: 0,
    },
    # code 0을 최근 사용자가 아닌 군에 포함하는 민감도 분석
    "sensitivity_code1_vs_code0_or_2": {
        1: 1,
        0: 0,
        2: 0,
    },
}

results = []

for analysis_name, code_map in analysis_defs.items():
    for group1, group2 in comparisons:
        sub = df[
            df["phenotype"].isin([group1, group2])
        ].copy()

        sub["group2"] = (
            sub["phenotype"] == group2
        ).astype(int)

        sub["recent_statin"] = (
            sub["statin_code"].map(code_map)
        )

        # 두 보정모델이 같은 환자를 사용하도록 미리 complete case 선택
        sub = sub.dropna(
            subset=[
                "LDL", "Age", "Sex", "BMI",
                "recent_statin"
            ]
        ).copy()

        if sub["group2"].nunique() != 2:
            print(
                f"건너뜀: {analysis_name}, {group2} vs {group1}"
                " — 한 군이 남지 않았습니다."
            )
            continue

        sub["recent_statin"] = sub["recent_statin"].astype(int)
        sub["Sex"] = sub["Sex"].astype(str)

        # Statin 값이 한 종류뿐이면 보정 모델은 추정 불가
        if sub["recent_statin"].nunique() < 2:
            print(
                f"건너뜀: {analysis_name}, {group2} vs {group1}"
                " — statin 사용 여부의 변이가 없습니다."
            )
            continue

        models = [
            (
                "age_sex_BMI",
                "LDL ~ group2 + Age + C(Sex) + BMI"
            ),
            (
                "age_sex_BMI_plus_recent_statin",
                "LDL ~ group2 + Age + C(Sex) + BMI"
                " + recent_statin"
            ),
        ]

        for model_name, formula in models:
            fit = smf.ols(
                formula, data=sub
            ).fit(cov_type="HC3")

            ci_low, ci_high = fit.conf_int().loc["group2"]

            results.append({
                "analysis": analysis_name,
                "contrast": f"{group2} vs {group1}",
                "effect_definition":
                    f"LDL in {group2} minus LDL in {group1}",
                "model": model_name,
                "n": len(sub),
                "group1_n": int((sub["group2"] == 0).sum()),
                "group2_n": int((sub["group2"] == 1).sum()),
                "recent_statin_users_n":
                    int(sub["recent_statin"].sum()),
                "LDL_adjusted_difference_mg_dL":
                    fit.params["group2"],
                "CI95_low": ci_low,
                "CI95_high": ci_high,
                "p_value": fit.pvalues["group2"],
                "statin_coefficient_mg_dL":
                    fit.params.get("recent_statin", np.nan),
            })

model_results = pd.DataFrame(results)
if model_results.empty:
    raise ValueError(
        "분석 가능한 대비가 없습니다. 결측 및 statin 코딩을 확인하세요."
    )

model_results["BH_FDR_q_within_analysis_model"] = np.nan

# 각 분석(primary/sensitivity) × 모델별 세 대비에 대해 FDR
for _, idx in model_results.groupby(
    ["analysis", "model"]
).groups.items():
    idx = list(idx)
    model_results.loc[
        idx, "BH_FDR_q_within_analysis_model"
    ] = multipletests(
        model_results.loc[idx, "p_value"],
        method="fdr_bh"
    )[1]

display(model_results)
model_results.to_csv(
    OUTPUT / "LDL_before_after_statin_adjustment.csv",
    index=False, encoding="utf-8-sig"
)

print("저장 폴더:", OUTPUT)

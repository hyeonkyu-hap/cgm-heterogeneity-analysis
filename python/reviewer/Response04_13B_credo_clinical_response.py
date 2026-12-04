"""Response 4-13B: reconstructed runner from the archived analysis cell.

Runs five predictor sets plus the training-mean comparator using an approved
one-row-per-participant Visit 1 CGM / paired V3-minus-V1 outcome CSV. The
original analysis used CONFIG.seed and original CSV row order. This adaptation
exports aggregate statistics only. It does not establish the CGM timing.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
from sklearn.model_selection import RepeatedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seed", type=int, required=True, help="Original CONFIG.seed")
    parser.add_argument("--reference", type=Path, help="Optional archived aggregate CSV to check")
    args = parser.parse_args()
    source, output = args.input, args.output
    output.mkdir(parents=True, exist_ok=False)
    d = pd.read_csv(source, dtype={"original_id": str})

    features = ["TIR", "TITR", "TAR", "HBGI", "TBR", "LBGI", "CV", "MAGE"]
    panels = {
        "GMI_TBR": ["GMI", "TBR"],
        "TIR_TAR_CV": ["TIR", "TAR", "CV"],
        "PCA_2": features,
        "DDRTree_2": ["snap_dim1", "snap_dim2"],
        "Pseudotime_State": ["mapped_Pseudotime", "mapped_State"],
    }
    outcomes = ["delta_HbA1c", "delta_IGI", "delta_Matsuda", "delta_DI"]

    numeric_cols = sorted(
        (set().union(*[set(v) for v in panels.values()]) | set(outcomes))
        - {"mapped_State"}
    )
    for col in numeric_cols:
        d[col] = pd.to_numeric(d[col], errors="coerce")
    d[numeric_cols] = d[numeric_cols].replace([np.inf, -np.inf], np.nan)

    required = numeric_cols + ["mapped_State", "original_id"]
    d = d.dropna(subset=required).copy().reset_index(drop=True)
    d["mapped_State"] = d["mapped_State"].astype(str)

    if len(d) != 24:
        raise ValueError(f"Expected exactly 24 complete participants; found {len(d)}.")
    if d["original_id"].duplicated().any():
        raise ValueError("대상자 ID가 중복됩니다.")

    pca_input = d.copy()
    for col in ["TAR", "HBGI", "TBR", "LBGI", "MAGE"]:
        if (pca_input[col] < 0).any():
            raise ValueError(f"{col}에 음수가 있어 log1p를 적용할 수 없습니다.")
        pca_input[col] = np.log1p(pca_input[col])

    splits = list(
        RepeatedKFold(
            n_splits=4,
            n_repeats=10,
            random_state=args.seed,
        ).split(d)
    )

    records = []
    for outcome in outcomes:
        y = d[outcome].to_numpy(dtype=float)

        for split_number, (train, test) in enumerate(splits):
            repeat = split_number // 4
            fold = split_number % 4

            null_pred = np.full(len(test), y[train].mean())
            for j, row in enumerate(test):
                records.append({
                    "outcome": outcome,
                    "model": "Null_mean",
                    "repeat": repeat,
                    "fold": fold,
                    "observed": y[row],
                    "predicted": null_pred[j],
                })

            for name, columns in panels.items():
                if name == "PCA_2":
                    x = pca_input
                    preprocessor = Pipeline([
                        ("scale", StandardScaler()),
                        ("pca", PCA(n_components=2)),
                    ])
                else:
                    x = d
                    categorical = [c for c in columns if c == "mapped_State"]
                    numerical = [c for c in columns if c != "mapped_State"]
                    transforms = [("numeric", StandardScaler(), numerical)]
                    if categorical:
                        transforms.append((
                            "state",
                            OneHotEncoder(handle_unknown="ignore"),
                            categorical,
                        ))
                    preprocessor = ColumnTransformer(transforms)

                model = Pipeline([
                    ("preprocess", preprocessor),
                    ("ridge", Ridge(alpha=1.0, solver="lsqr")),
                ])
                model.fit(x.iloc[train][columns], y[train])
                pred = model.predict(x.iloc[test][columns])

                for j, row in enumerate(test):
                    records.append({
                            "outcome": outcome,
                        "model": name,
                        "repeat": repeat,
                        "fold": fold,
                        "observed": y[row],
                        "predicted": pred[j],
                    })

    oof = pd.DataFrame(records)

    metrics = []
    for (outcome, name, repeat), g in oof.groupby(
        ["outcome", "model", "repeat"], sort=False
    ):
        metrics.append({
            "outcome": outcome,
            "model": name,
            "repeat": repeat,
            "n": len(g),
            "RMSE": np.sqrt(mean_squared_error(g["observed"], g["predicted"])),
            "MAE": mean_absolute_error(g["observed"], g["predicted"]),
            "R2": r2_score(g["observed"], g["predicted"]),
        })

    metrics = pd.DataFrame(metrics)
    metrics.to_csv(output / "repeat_metrics.csv", index=False)

    summary = (
        metrics.groupby(["outcome", "model"], as_index=False)
        .agg(
            n=("n", "first"),
            RMSE_mean=("RMSE", "mean"),
            RMSE_sd=("RMSE", "std"),
            MAE_mean=("MAE", "mean"),
            R2_mean=("R2", "mean"),
        )
    )
    null_rmse = summary.loc[
        summary["model"].eq("Null_mean"), ["outcome", "RMSE_mean"]
    ].rename(columns={"RMSE_mean": "Null_RMSE"})
    summary = summary.merge(null_rmse, on="outcome", validate="many_to_one")
    summary["RMSE_vs_Null"] = summary["RMSE_mean"] - summary["Null_RMSE"]
    summary = summary.sort_values(["outcome", "RMSE_mean"])
    summary.to_csv(output / "intervention_model_comparison.csv", index=False)



    print(f"Analyzed {len(d)} participants; wrote aggregate outputs to {output}")
    if args.reference is not None:
        keys = ["outcome", "model"]
        verify = ["n", "RMSE_mean", "RMSE_sd"]
        archived = pd.read_csv(args.reference)
        checked = archived[keys + verify].merge(
            summary[keys + verify], on=keys, how="outer",
            suffixes=("_reference", "_rerun"), validate="one_to_one", indicator=True
        )
        checked["match_printed_4dp"] = checked["_merge"].eq("both")
        for key in verify:
            checked["match_printed_4dp"] &= checked[f"{key}_reference"].map("{:.4f}".format).eq(
                checked[f"{key}_rerun"].map("{:.4f}".format))
        checked.to_csv(output / "aggregate_comparison.csv", index=False)
        if len(checked) != 24 or not checked["match_printed_4dp"].all():
            raise SystemExit("Archived comparison did not match all 24 rows; verify input, row order, seed and package versions.")
        print("All five-model and training-mean RMSE mean/SD pairs match at four decimals.")


if __name__ == "__main__":
    main()


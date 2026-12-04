"""Recreate the restricted 4-13B input from approved historical exports.

The output contains participant-level clinical and CGM data. Save it only
to an approved private workspace; never include it in the reviewer ZIP or git
repository. The original merged CSV is preferred for an exact reproduction.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

OUTCOMES = ("HbA1c", "IGI", "Matsuda", "DI")


def normalize_id(s):
    return (s.astype("string").str.strip().str.replace(r"^K0*", "", regex=True)
            .str.replace(r"\.0$", "", regex=True))


def check_ids(s, label):
    if s.isna().any() or s.eq("").any() or s.duplicated().any():
        raise ValueError(f"{label}: subject IDs must be present and unique after normalization.")


def calc_indices(workbook, sheet, prefix, suffix):
    d = pd.read_excel(workbook, sheet_name=sheet)
    d.columns = d.columns.astype(str).str.strip()
    ids = normalize_id(d["id"])
    check_ids(ids, sheet)
    h = pd.to_numeric(d[f"{prefix}_OGTT_HbA1c"], errors="coerce")
    g, i = [d[[f"{prefix}_OGTT_{kind}{k}" for k in range(1, 6)]]
            .apply(pd.to_numeric, errors="coerce") for kind in ("glucose", "insulin")]
    g0, g30, i0, i30 = g.iloc[:, 0], g.iloc[:, 1], i.iloc[:, 0], i.iloc[:, 1]
    mean_g, mean_i = g.mean(axis=1, skipna=False), i.mean(axis=1, skipna=False)
    with np.errstate(divide="ignore", invalid="ignore"):
        igi = ((i30 - i0) / (g30 - g0)).where((g30 - g0) > 0)
        matsuda = (10000 / np.sqrt(g0 * i0 * mean_g * mean_i)).where(
            (g0 > 0) & (i0 > 0) & (mean_g > 0) & (mean_i > 0)
        )
    return pd.DataFrame({"original_id": ids, f"HbA1c_{suffix}": h, f"IGI_{suffix}": igi,
                         f"Matsuda_{suffix}": matsuda, f"DI_{suffix}": igi * matsuda})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ogtt", type=Path, required=True)
    parser.add_argument("--cgm", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    v1 = calc_indices(args.ogtt, "baseline", "Visit 1", "V1")
    v3 = calc_indices(args.ogtt, "12wk", "Visit 5", "V3")
    paired = v1.merge(v3, on="original_id", how="inner", sort=False, validate="one_to_one")
    for name in OUTCOMES:
        paired[f"delta_{name}"] = paired[f"{name}_V3"] - paired[f"{name}_V1"]
    paired["_subject"] = normalize_id(paired["original_id"])
    cgm = pd.read_csv(args.cgm, dtype={"original_id": str})
    baseline = cgm.loc[pd.to_numeric(cgm["visit_rank"], errors="coerce").eq(1)].copy()
    baseline["_subject"] = normalize_id(baseline["original_id"])
    check_ids(baseline["_subject"], "Visit 1 CGM")
    joined = paired.merge(baseline.drop(columns=["original_id", "visit_rank"]),
                          on="_subject", how="inner", sort=False, validate="one_to_one")
    if len(joined) != 24:
        raise ValueError(f"Expected the archived cohort of 24 matched participants; found {len(joined)}.")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    joined.to_csv(args.output, index=False, encoding="utf-8-sig", mode="x")
    print("Prepared 24 matched participants. This file is restricted, not for upload.")


if __name__ == "__main__":
    main()

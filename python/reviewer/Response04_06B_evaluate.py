"""Recompute Response 4-6B concordance tables from matched DDRTree orderings."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


def evaluate(path, expected_n=7671):
    df = pd.read_csv(path, dtype={"id": str}, usecols=["id", "dimension", "Pseudotime", "State"])
    df["id"] = df["id"].str.strip().str.replace(r"\.0+$", "", regex=True)
    if df.isna().any().any() or df["id"].eq("").any() or set(df["dimension"]) != {1, 2, 3, 4}:
        raise ValueError("Expected complete data for dimensions 1 through 4.")
    if df.duplicated(["id", "dimension"]).any():
        raise ValueError("Duplicate participant/dimension pairs.")
    pt = df.pivot(index="id", columns="dimension", values="Pseudotime")
    state = df.pivot(index="id", columns="dimension", values="State")
    if len(pt) != expected_n or not np.isfinite(pt.to_numpy()).all() or state.isna().any().any():
        raise ValueError("Expected identical participant IDs across all dimensions.")
    if (pt.max() == pt.min()).any():
        raise ValueError("A dimension has constant pseudotime.")
    pt = (pt - pt.min()) / (pt.max() - pt.min())
    pt.columns = [f"{d}D" for d in pt.columns]
    rows, cross_tabs = [], {}
    ref = state[2].astype(int)
    for d in (1, 3, 4):
        other = state[d].astype(int)
        rows.append(dict(comparison=f"2D vs {d}D", reference_states=ref.nunique(),
                         comparison_states=other.nunique(), ARI=adjusted_rand_score(ref, other),
                         NMI=normalized_mutual_info_score(ref, other)))
        if d != 1:
            cross_tabs[d] = 100 * pd.crosstab(ref, other, normalize="index",
                                             rownames=["State_2D"], colnames=[f"State_{d}D"])
    return pt.corr(method="spearman"), pd.DataFrame(rows), cross_tabs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ordering_csv", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    corr, agreement, tabs = evaluate(args.ordering_csv)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    corr.to_csv(args.output_dir / "pseudotime_correlation_matrix.csv")
    agreement.to_csv(args.output_dir / "state_stability_2D_reference.csv", index=False)
    for dim, tab in tabs.items():
        tab.to_csv(args.output_dir / f"State_contingency_2D_vs_{dim}D.csv")


if __name__ == "__main__":
    main()
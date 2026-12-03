"""Run the two prespecified longitudinal definitions without mixing their inputs."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import pandas as pd
from paired_change import plot_fig7d

DEFINITIONS = {
    "primary": ("Remission_FBS_OGTT_calc", (13, 11)),
    "hba1c": ("Remission_HbA1c_calc", (18, 6)),
}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("visits", help="Authorized table of projected visit pseudotime values")
    parser.add_argument("labels", help="Authorized table of fixed week-12 classification")
    parser.add_argument("output", type=Path, help="Separate output directory")
    parser.add_argument("--definition", choices=DEFINITIONS, required=True)
    parser.add_argument("--check-study-counts", action="store_true",
                        help="Verify published study-group counts from the supplied classifications")
    args = parser.parse_args()
    visits, labels = [pd.read_csv(f, dtype={"original_id": str}) for f in (args.visits, args.labels)]
    column, counts = DEFINITIONS[args.definition]
    if args.check_study_counts:
        from paired_change import prepare_data
        participant_groups = (prepare_data(visits, labels, column)
                              .drop_duplicates("_id")["_rem"])
        observed = (participant_groups.eq(1).sum(), participant_groups.eq(0).sum())
        if observed != counts or participant_groups.isna().any():
            raise ValueError(f"Observed group counts {observed}; expected {counts}. No labels changed.")
    plot_fig7d(visits, labels, outdir=args.output, remission_col=column, show=False)

if __name__ == "__main__":
    main()

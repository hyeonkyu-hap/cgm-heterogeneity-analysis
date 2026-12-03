"""Fig. 7D: preserve the original two-panel paired plot; update inference only.

Dependencies: numpy, pandas, matplotlib, scipy>=1.13, statsmodels.
Notebook: import this file, then call plot_fig7d(followup_obs_model, remission_df,...).
The remission column must already contain the FINAL V3 classification.
No remission definition or pseudotime is recalculated.
"""
from pathlib import Path
import json
import re
import warnings
import numpy as np
import pandas as pd
import scipy
from scipy.stats import wilcoxon, PermutationMethod
from statsmodels.stats.multitest import multipletests
import matplotlib
import matplotlib.pyplot as plt

VISITS = ["V1", "V2", "V3"]
REM_COL = "Remission_FBS_OGTT_calc"

def _id_key(value):
    # Match the original notebook's K/leading-zero handling, with collision checks below.
    if pd.isna(value) or not str(value).strip():
        raise ValueError("Missing participant ID.")
    value = str(value).strip()
    value = re.sub(r"^K", "", value, flags=re.I)
    if re.fullmatch(r"[0-9]+\.0+", value):
        value = value.split(".")[0]
    value = value.lstrip("0") or "0"
    return value

def _add_key(df):
    df = df.copy()
    df["_id"] = df["original_id"].map(_id_key)
    names = df.assign(_raw=df["original_id"].astype(str)).groupby("_id")["_raw"].nunique()
    if (names > 1).any():
        raise ValueError("Different original IDs collapse to the same normalized ID; resolve them first.")
    return df

def _binary(value):
    if pd.isna(value):
        return np.nan
    key = str(value).strip().lower()
    if key in {"1", "1.0", "true"}:
        return 1.0
    if key in {"0", "0.0", "false"}:
        return 0.0
    raise ValueError(f"Invalid remission value: {value!r}. Use 0/1 or True/False.")

def prepare_data(followup, remission=None, remission_col=REM_COL):
    required = {"original_id", "visit_serial", "mapped_Pseudotime"}
    missing = required - set(followup.columns)
    if missing:
        raise ValueError(f"Missing follow-up columns: {sorted(missing)}")
    data = _add_key(followup)
    data["visit_serial"] = data["visit_serial"].astype(str).str.strip().str.upper()
    if not data["visit_serial"].isin(VISITS).all():
        raise ValueError("visit_serial must contain V1, V2 or V3.")
    if data.duplicated(["_id", "visit_serial"]).any():
        raise ValueError("Duplicate participant/visit rows: resolve before analysis; no averaging is performed.")
    data["mapped_Pseudotime"] = pd.to_numeric(data["mapped_Pseudotime"], errors="raise")
    data["mapped_Pseudotime"] = data["mapped_Pseudotime"].replace([np.inf, -np.inf], np.nan)
    source = data if remission is None else _add_key(remission)
    if remission_col not in source:
        raise ValueError(f"Missing final V3 classification column: {remission_col}")
    source = source[["_id", remission_col]].copy()
    source["_rem"] = source[remission_col].map(_binary)
    source = source.dropna(subset=["_rem"])
    if (source.groupby("_id")["_rem"].nunique() > 1).any():
        raise ValueError("Remission status changes within a participant. Supply a fixed FINAL V3 classification.")
    status = source.drop_duplicates("_id").set_index("_id")["_rem"]
    data["_rem"] = data["_id"].map(status)
    # If both tables contain status, do not silently override a conflicting value.
    if remission is not None and remission_col in data:
        old = data[remission_col].map(_binary)
        conflict = old.notna() & data["_rem"].notna() & old.ne(data["_rem"])
        if conflict.any():
            raise ValueError("Remission labels conflict between follow-up and remission tables.")
    return data

def plot_fig7d(followup, remission=None, outdir="results/fig7d",
              remission_col=REM_COL, colors=None, markers=None, format_ax=None,
              figsize=(7.2, 4.6), ylim=None, seed=20261013,
              n_resamples=99999, show=True, save_figure=None):
    """Return (figure, stats). Plots all available visits; tests V1–V3 pairs only.

    Two-sided Wilcoxon signed-rank tests use sign permutations, handling tied
    absolute differences. Zero differences are omitted from the signed ranks.
    Exact enumeration is used when possible; otherwise seeded Monte Carlo.
    Holm correction covers the two planned subgroup tests (family size = 2).
    No covariate adjustment and no group-by-visit interaction test are performed.
    Signed-rank inference assumes symmetric paired differences under its null.
    """
    data = prepare_data(followup, remission, remission_col)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    colors = colors or {"V1": "#4C78A8", "V2": "#F4B400", "V3": "#D62728"}
    markers = markers or {"V1": "o", "V2": "s", "V3": "^"}
    rows, pairs = [], []
    for index, (status, label) in enumerate([(1, "Remission"), (0, "Non-remission")]):
        group = data[data["_rem"].eq(status)]
        wide = group.pivot(index="_id", columns="visit_serial",
                           values="mapped_Pseudotime").reindex(columns=VISITS)
        # V2 is NOT required for the V1–V3 paired test.
        paired = wide.dropna(subset=["V1", "V3"])
        delta = paired["V3"] - paired["V1"]
        # Round only numerical subtraction noise, not the plotted measurements.
        d = np.round(delta.to_numpy(dtype=float), 12)
        nonzero = d[d != 0]
        p, stat, mode = np.nan, np.nan, "insufficient_pairs"
        if len(paired) >= 3:
            if not len(nonzero):
                p, stat, mode = 1.0, 0.0, "all_differences_zero"
            else:
                test = wilcoxon(nonzero, alternative="two-sided", zero_method="wilcox",
                    method=PermutationMethod(n_resamples=n_resamples, batch=1000,
                                             random_state=seed + index))
                p, stat = float(test.pvalue), float(test.statistic)
                mode = ("exact_sign_permutation" if 2**len(nonzero) <= n_resamples
                        else "monte_carlo_sign_permutation")
        row = dict(group=label, n_plot=group.dropna(subset=["mapped_Pseudotime"])["_id"].nunique(),
                   n_pairs=len(paired), n_nonzero=len(nonzero),
                   V1_median_paired=paired["V1"].median(),
                   V3_median_paired=paired["V3"].median(),
                   median_within_person_change=delta.median(),
                   wilcoxon_statistic=stat, p_raw=p, p_method=mode)
        for v in VISITS:
            vals = group.loc[group["visit_serial"].eq(v), "mapped_Pseudotime"].dropna()
            row[f"n_{v}"], row[f"median_{v}_plotted"] = len(vals), vals.median()
        rows.append(row)
        pairs.append(paired.reset_index().assign(group=label, delta_V3_minus_V1=delta.to_numpy()))
    stats = pd.DataFrame(rows)
    valid = stats["p_raw"].notna()
    # Retain the planned family of two even if one subgroup is untestable.
    adjusted = multipletests(stats["p_raw"].fillna(1).to_numpy(), method="holm")[1]
    stats["p_holm"] = np.where(valid, adjusted, np.nan)
    stats["holm_family_size"] = 2

    with plt.rc_context({"pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"}):
        fig, axes = plt.subplots(1, 2, figsize=figsize, sharey=True)
        rng = np.random.default_rng(seed)
        for ax, status, row in zip(axes, [1, 0], stats.to_dict("records")):
            group = data[data["_rem"].eq(status)].dropna(subset=["mapped_Pseudotime"]).copy()
            group["_visit_order"] = group["visit_serial"].map({v: i for i, v in enumerate(VISITS)})
            for _, sub in group.groupby("_id", sort=True):
                sub = sub.sort_values("_visit_order")
                ax.plot(sub["_visit_order"], sub["mapped_Pseudotime"], color="black",
                        linewidth=.65, alpha=.25, zorder=1)
            for i, visit in enumerate(VISITS):
                sub = group[group["visit_serial"].eq(visit)].sort_values("_id")
                ax.scatter(i + rng.normal(0, .035, len(sub)), sub["mapped_Pseudotime"],
                           s=32, color=colors.get(visit, "gray"), marker=markers.get(visit, "o"),
                           edgecolors="black", linewidths=.25, alpha=.85, zorder=3)
            med = group.groupby("visit_serial")["mapped_Pseudotime"].median().reindex(VISITS)
            ax.plot(range(3), med.to_numpy(), color="black", linewidth=1.6,
                    marker="D", markersize=5, zorder=4)
            p = row["p_holm"]
            ptext = "NA" if pd.isna(p) else f"{p:.3g}"
            ax.text(.03, .97, f"V1–V3: Holm P={ptext}\npaired n={row['n_pairs']}",
                    transform=ax.transAxes, ha="left", va="top", fontsize=7)
            ax.set_xticks(range(3))
            ax.set_xticklabels(VISITS, rotation=90)
            ax.set_title(f"{row['group']} (n={row['n_plot']})")
            ax.set_xlabel("Visit")
            ax.set_ylabel("Mapped pseudotime")
            if format_ax is not None:
                format_ax(ax)
            else:
                ax.tick_params(axis="both", labelsize=8)
                ax.xaxis.label.set_size(9)
                ax.yaxis.label.set_size(9)
                ax.title.set_size(10)
                ax.spines["top"].set_visible(False)
                ax.spines["right"].set_visible(False)
            if ylim is not None:
                ax.set_ylim(*ylim)
        if ylim is None:
            low, high = axes[0].get_ylim()
            axes[0].set_ylim(low, high + .18 * (high - low))
        fig.tight_layout()
        base = outdir / "Fig7D_original_style_Holm"
        if save_figure is not None:
            save_figure(fig, base.with_suffix(".pdf"), bbox_inches="tight", facecolor="white", transparent=False)
        else:
            for ext in ("pdf", "svg", "png"):
                fig.savefig(base.with_suffix("."+ext), dpi=600, bbox_inches="tight",
                            facecolor="white", transparent=False)
            fig.savefig(base.with_suffix(".tiff"), dpi=600, bbox_inches="tight",
                        facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    stats.to_csv(outdir/"Fig7D_statistics.csv", index=False, float_format="%.17g")
    pd.concat(pairs, ignore_index=True).to_csv(outdir/"Fig7D_paired_values_PRIVATE.csv", index=False)
    data.to_csv(outdir/"Fig7D_plot_data_PRIVATE.csv", index=False)
    audit = {
        "python_note": "No pseudotime or remission recalculation; supplied final labels used.",
        "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
        "matplotlib": matplotlib.__version__, "seed": seed, "n_resamples": n_resamples,
        "difference_round_decimals": 12, "minimum_pairs": 3, "holm_family_size": 2,
        "n_participants_missing_remission": int(data.loc[data["_rem"].isna(), "_id"].nunique()),
        "n_missing_or_nonfinite_pseudotime_rows": int(data["mapped_Pseudotime"].isna().sum()),
        "colors": colors, "markers": markers,
    }
    (outdir/"Fig7D_settings.json").write_text(json.dumps(audit, indent=2, default=str))
    if audit["n_participants_missing_remission"]:
        warnings.warn("Some participants lack final remission classification and were not plotted; see settings.")
    print(stats[["group", "n_plot", "n_pairs", "p_raw", "p_holm"]].to_string(index=False))
    print(f"Saved: {outdir.resolve()}")
    if show:
        plt.show()
    return fig, stats

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fu", required=True)
    parser.add_argument("--remission")
    parser.add_argument("--remission-col", default=REM_COL)
    parser.add_argument("--out", default="results/fig7d")
    args = parser.parse_args()
    fu = pd.read_csv(args.fu, dtype={"original_id": str})
    rem = pd.read_csv(args.remission, dtype={"original_id": str}) if args.remission else None
    plot_fig7d(fu, rem, outdir=args.out, remission_col=args.remission_col)


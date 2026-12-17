"""Compare RNA-seq gene expression between two or more groups of babies.

Usage:
    python compare_groups.py counts.csv samples.csv --group feeding
    python compare_groups.py counts.csv samples.csv --group feeding --groups formula breastfed

See README.md for the input format, the statistics and the output files.
"""

import argparse
import itertools
import os
import re
import sys
import warnings

import matplotlib

matplotlib.use("Agg")  # write PNG files without opening a window
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

FOLD_CHANGE_CUTOFF = 1.5
P_VALUE_CUTOFF = 0.05
PSEUDOCOUNT = 1  # added to mean CPM so genes with no reads do not divide by zero


class InputError(Exception):
    """Raised when the input files or arguments are not valid."""


# ---------- reading and checking the input ----------

def load_counts(path):
    """Read the counts file: one row per gene, one column per sample."""
    counts = pd.read_csv(path, index_col=0)
    counts.index = counts.index.astype(str)
    numeric = counts.apply(pd.to_numeric, errors="coerce")
    if numeric.isna().any().any():
        raise InputError(f"{path}: all counts must be numbers")
    if (numeric < 0).any().any():
        raise InputError(f"{path}: counts cannot be negative")
    return numeric


def load_samples(path):
    """Read the samples file: one row per sample, with a 'sample' column."""
    samples = pd.read_csv(path, dtype=str)
    if "sample" not in samples.columns:
        raise InputError(f"{path}: needs a 'sample' column")
    return samples


def select_groups(counts, samples, group_column, groups=None):
    """Return {group name: [sample names]} for the groups to compare.

    groups is a list of group names, or None for all groups in the column.
    """
    in_samples = set(samples["sample"])
    in_counts = set(counts.columns)
    missing = sorted(in_samples - in_counts)
    if missing:
        raise InputError(f"samples missing from the counts file: {', '.join(missing)}")
    missing = sorted(in_counts - in_samples)
    if missing:
        raise InputError(f"samples missing from the samples file: {', '.join(missing)}")

    if group_column not in samples.columns or group_column == "sample":
        raise InputError(f"grouping column '{group_column}' not found in the samples file")

    available = list(dict.fromkeys(samples[group_column].dropna()))
    if groups is None:
        groups = available
    else:
        unknown = [g for g in groups if g not in available]
        if unknown:
            raise InputError(f"group(s) not found in column '{group_column}': {', '.join(unknown)}")
        groups = list(dict.fromkeys(groups))

    if len(groups) < 2:
        raise InputError("need at least 2 groups to compare")

    selected = {}
    for group in groups:
        members = samples.loc[samples[group_column] == group, "sample"].tolist()
        if len(members) < 2:
            raise InputError(f"group '{group}' has {len(members)} sample(s); at least 2 are needed")
        selected[group] = members
    return selected


# ---------- statistics ----------

def to_cpm(counts):
    """Normalize each sample (column) to counts per million."""
    totals = counts.sum(axis=0)
    if (totals == 0).any():
        empty = ", ".join(totals[totals == 0].index)
        raise InputError(f"samples with no reads at all: {empty}")
    return counts / totals * 1_000_000


def bh_fdr(p_values):
    """Benjamini-Hochberg adjusted p-values. Missing p-values stay missing."""
    p = np.asarray(p_values, dtype=float)
    fdr = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    n = ok.sum()
    if n == 0:
        return fdr
    order = np.argsort(p[ok])
    ranked = p[ok][order] * n / np.arange(1, n + 1)
    # make the values non-decreasing from the smallest p-value up
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adjusted = np.empty(n)
    adjusted[order] = np.minimum(ranked, 1)
    fdr[ok] = adjusted
    return fdr


def _is_constant(values):
    return np.all(values == values[0])


def anova_table(cpm, groups):
    """One-way ANOVA per gene across all groups."""
    rows = []
    for gene, values in cpm.iterrows():
        row = {"gene": gene}
        arrays = [values[members].to_numpy() for members in groups.values()]
        for group, array in zip(groups, arrays):
            row[f"mean_cpm_{group}"] = array.mean()
        if _is_constant(np.concatenate(arrays)):
            row["anova_p_value"] = np.nan
        else:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                row["anova_p_value"] = stats.f_oneway(*arrays).pvalue
        rows.append(row)

    table = pd.DataFrame(rows)
    table["anova_fdr"] = bh_fdr(table["anova_p_value"])
    table["significant"] = np.where(table["anova_p_value"] < P_VALUE_CUTOFF, "yes", "no")
    return table.sort_values("anova_p_value", na_position="last").reset_index(drop=True)


def pairwise_table(cpm, groups, significant_genes):
    """Fold change and Welch's t-test per gene for every pair of groups."""
    significant_genes = set(significant_genes)
    tables = []
    for group_a, group_b in itertools.combinations(groups, 2):
        rows = []
        for gene, values in cpm.iterrows():
            a = values[groups[group_a]].to_numpy()
            b = values[groups[group_b]].to_numpy()
            fold_change = (a.mean() + PSEUDOCOUNT) / (b.mean() + PSEUDOCOUNT)
            if _is_constant(np.concatenate([a, b])):
                p_value = np.nan
            else:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    p_value = stats.ttest_ind(a, b, equal_var=False).pvalue
            rows.append({
                "gene": gene,
                "group_a": group_a,
                "group_b": group_b,
                "mean_cpm_a": a.mean(),
                "mean_cpm_b": b.mean(),
                "fold_change": fold_change,
                "log2_fold_change": np.log2(fold_change),
                "p_value": p_value,
            })
        pair = pd.DataFrame(rows)
        pair["fdr"] = bh_fdr(pair["p_value"])
        big_change = (pair["fold_change"] >= FOLD_CHANGE_CUTOFF) | (
            pair["fold_change"] <= 1 / FOLD_CHANGE_CUTOFF)
        is_different = (pair["gene"].isin(significant_genes) & big_change
                        & (pair["p_value"] < P_VALUE_CUTOFF))
        pair["different"] = np.where(is_different, "yes", "no")
        tables.append(pair.sort_values("p_value", na_position="last"))
    return pd.concat(tables, ignore_index=True)


# ---------- output ----------

def safe_name(text):
    """Turn a group name into something safe for a file name."""
    return re.sub(r"[^A-Za-z0-9_-]+", "_", text).strip("_")


def volcano_plot(pair, group_a, group_b, path):
    """Save a volcano plot of one pair of groups."""
    data = pair.dropna(subset=["p_value"])
    x = data["log2_fold_change"]
    # p-values of exactly 0 would give infinity, so cap them at the smallest float
    y = -np.log10(data["p_value"].clip(lower=np.finfo(float).tiny))
    different = data["different"] == "yes"

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.scatter(x[~different], y[~different], s=10, color="lightgray", label="not different")
    up = different & (x > 0)
    down = different & (x < 0)
    ax.scatter(x[up], y[up], s=14, color="tab:red", label=f"higher in {group_a}")
    ax.scatter(x[down], y[down], s=14, color="tab:blue", label=f"higher in {group_b}")

    cutoff = np.log2(FOLD_CHANGE_CUTOFF)
    ax.axvline(cutoff, color="gray", linestyle="--", linewidth=0.8)
    ax.axvline(-cutoff, color="gray", linestyle="--", linewidth=0.8)
    ax.axhline(-np.log10(P_VALUE_CUTOFF), color="gray", linestyle="--", linewidth=0.8)

    ax.set_xlabel(f"log2 fold change ({group_a} / {group_b})")
    ax.set_ylabel("-log10 p-value")
    ax.set_title(f"{group_a} vs. {group_b}")
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def print_summary(groups, anova, pairwise):
    print("Samples per group:")
    for group, members in groups.items():
        print(f"  {group:<20}{len(members):>4}")

    tested = anova["anova_p_value"].notna().sum()
    significant = (anova["significant"] == "yes").sum()
    print(f"\nGenes: {len(anova)} total, {tested} tested, "
          f"{significant} significant in the ANOVA (p < {P_VALUE_CUTOFF})")

    print(f"\n{'pair':<40}{'different':>10}{'higher A':>10}{'higher B':>10}")
    for (group_a, group_b), pair in pairwise.groupby(["group_a", "group_b"], sort=False):
        different = pair["different"] == "yes"
        up = (different & (pair["log2_fold_change"] > 0)).sum()
        down = (different & (pair["log2_fold_change"] < 0)).sum()
        print(f"{group_a + ' vs. ' + group_b:<40}{different.sum():>10}{up:>10}{down:>10}")


def run(counts_path, samples_path, group_column, groups=None, out_dir="results"):
    """Run the whole analysis and write the output files. Returns the two tables."""
    counts = load_counts(counts_path)
    samples = load_samples(samples_path)
    selected = select_groups(counts, samples, group_column, groups)

    cpm = to_cpm(counts)
    anova = anova_table(cpm, selected)
    significant = anova.loc[anova["significant"] == "yes", "gene"]
    pairwise = pairwise_table(cpm, selected, significant)

    plots_dir = os.path.join(out_dir, "plots")
    os.makedirs(plots_dir, exist_ok=True)
    anova.to_csv(os.path.join(out_dir, "anova_results.csv"), index=False)
    pairwise.to_csv(os.path.join(out_dir, "pairwise_results.csv"), index=False)
    for (group_a, group_b), pair in pairwise.groupby(["group_a", "group_b"], sort=False):
        name = f"volcano_{safe_name(group_a)}_vs_{safe_name(group_b)}.png"
        volcano_plot(pair, group_a, group_b, os.path.join(plots_dir, name))

    print_summary(selected, anova, pairwise)
    print(f"\nResults saved in {out_dir}/")
    return anova, pairwise


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Compare gene expression between groups of babies.")
    parser.add_argument("counts", help="counts CSV: one row per gene, one column per sample")
    parser.add_argument("samples", help="samples CSV with a 'sample' column and grouping columns")
    parser.add_argument("--group", required=True, help="grouping column in the samples file")
    parser.add_argument("--groups", nargs="+", help="groups to compare (default: all)")
    parser.add_argument("--out", default="results", help="output folder (default: results)")
    args = parser.parse_args(argv)

    try:
        run(args.counts, args.samples, args.group, args.groups, args.out)
    except (InputError, FileNotFoundError) as error:
        sys.exit(f"Error: {error}")


if __name__ == "__main__":
    main()

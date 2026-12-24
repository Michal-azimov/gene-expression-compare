"""Compare RNA-seq gene expression between two or more groups of babies.

Usage:
    python compare_groups.py counts.csv samples.csv --group feeding
    python compare_groups.py counts.csv samples.csv --group feeding --groups formula breastfed
    python compare_groups.py counts.csv samples.csv --group feeding --fc 2 --p 0.05 --use-fdr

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
NORMALIZATIONS = ("cpm", "median-ratios")
HEATMAP_GENES = 30  # at most this many genes in the heatmap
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
    numeric.index = unique_names(numeric.index)
    return numeric


def unique_names(genes):
    """Number the repeats of a gene name (GENE, GENE (2), ...) and print a warning.

    The results are looked up by gene name, so two rows must not share one.
    """
    repeated = genes[genes.duplicated()].unique()
    if len(repeated) == 0:
        return genes
    shown = ", ".join(repeated[:5]) + (", ..." if len(repeated) > 5 else "")
    print(f"Warning: {len(repeated)} gene name(s) appear more than once: {shown}. "
          "The repeats are numbered, for example 'GENE (2)'.", file=sys.stderr)
    seen = {}
    names = []
    for gene in genes:
        seen[gene] = seen.get(gene, 0) + 1
        names.append(gene if seen[gene] == 1 else f"{gene} ({seen[gene]})")
    return pd.Index(names, name=genes.name)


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
    names = samples["sample"].dropna()
    duplicated = names[names.duplicated()].unique()
    if len(duplicated):
        raise InputError(f"samples listed more than once: {', '.join(duplicated)}")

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


def size_factors(counts):
    """Size factor of each sample, with the median-of-ratios method of DESeq2.

    Each count is divided by the geometric mean of its gene over all samples.
    The size factor of a sample is the median of these ratios. Only genes with
    reads in every sample can be used, because the geometric mean of the others
    is zero. Returns the size factors and the number of genes used.
    """
    usable = counts[(counts > 0).all(axis=1)]
    if usable.empty:
        raise InputError("--norm median-ratios needs at least one gene with reads in "
                         "every sample, and there is none. Use --norm cpm instead")
    logs = np.log(usable)
    ratios = logs.sub(logs.mean(axis=1), axis=0)
    return np.exp(ratios.median(axis=0)), len(usable)


def to_median_ratios(counts):
    """Normalize each sample (column) by its size factor.

    All values are then multiplied by one number, so that the samples have
    1,000,000 reads on average. This keeps the values on the scale of CPM and
    does not change any fold change between samples.
    """
    factors, genes_used = size_factors(counts)
    print(f"Size factors calculated from {genes_used} gene(s) with reads in every sample")
    normalized = counts / factors
    return normalized * (1_000_000 / normalized.sum(axis=0).mean())


def normalize(counts, method="cpm"):
    if method == "cpm":
        return to_cpm(counts)
    if method == "median-ratios":
        return to_median_ratios(counts)
    raise InputError(f"unknown normalization '{method}', "
                     f"choose from: {', '.join(NORMALIZATIONS)}")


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


def anova_table(cpm, groups, p_cutoff=P_VALUE_CUTOFF, use_fdr=False):
    """One-way ANOVA per gene across all groups.

    A gene is significant if its p-value (or its FDR, with use_fdr) is below p_cutoff.
    """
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
    tested = table["anova_fdr"] if use_fdr else table["anova_p_value"]
    table["significant"] = np.where(tested < p_cutoff, "yes", "no")
    return table.sort_values("anova_p_value", na_position="last").reset_index(drop=True)


def pairwise_table(cpm, groups, significant_genes, fc_cutoff=FOLD_CHANGE_CUTOFF,
                   p_cutoff=P_VALUE_CUTOFF, use_fdr=False):
    """Fold change and Welch's t-test per gene for every pair of groups.

    A gene is different in a pair if it is in significant_genes, its fold change
    is at least fc_cutoff in either direction, and its p-value (or its FDR,
    with use_fdr) is below p_cutoff.
    """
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
        big_change = (pair["fold_change"] >= fc_cutoff) | (
            pair["fold_change"] <= 1 / fc_cutoff)
        tested = pair["fdr"] if use_fdr else pair["p_value"]
        is_different = (pair["gene"].isin(significant_genes) & big_change
                        & (tested < p_cutoff))
        pair["different"] = np.where(is_different, "yes", "no")
        tables.append(pair.sort_values("p_value", na_position="last"))
    return pd.concat(tables, ignore_index=True)


# ---------- output ----------

def safe_name(text):
    """Turn a group name into something safe for a file name."""
    return re.sub(r"[^A-Za-z0-9_-]+", "_", text).strip("_")


def volcano_plot(pair, group_a, group_b, path, fc_cutoff=FOLD_CHANGE_CUTOFF,
                 p_cutoff=P_VALUE_CUTOFF, use_fdr=False):
    """Save a volcano plot of one pair of groups.

    The y-axis shows the p-value, or the FDR with use_fdr, so the dashed line
    matches the cutoff that was used.
    """
    column = "fdr" if use_fdr else "p_value"
    data = pair.dropna(subset=[column])
    x = data["log2_fold_change"]
    # p-values of exactly 0 would give infinity, so cap them at the smallest float
    y = -np.log10(data[column].clip(lower=np.finfo(float).tiny))
    different = data["different"] == "yes"

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.scatter(x[~different], y[~different], s=10, color="lightgray", label="not different")
    up = different & (x > 0)
    down = different & (x < 0)
    ax.scatter(x[up], y[up], s=14, color="tab:red", label=f"higher in {group_a}")
    ax.scatter(x[down], y[down], s=14, color="tab:blue", label=f"higher in {group_b}")

    cutoff = np.log2(fc_cutoff)
    ax.axvline(cutoff, color="gray", linestyle="--", linewidth=0.8)
    ax.axvline(-cutoff, color="gray", linestyle="--", linewidth=0.8)
    ax.axhline(-np.log10(p_cutoff), color="gray", linestyle="--", linewidth=0.8)

    ax.set_xlabel(f"log2 fold change ({group_a} / {group_b})")
    ax.set_ylabel("-log10 FDR" if use_fdr else "-log10 p-value")
    ax.set_title(f"{group_a} vs. {group_b}")
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def heatmap_table(cpm, groups, anova, pairwise, limit=HEATMAP_GENES):
    """Values for the heatmap: one row per gene, one column per sample.

    Takes the genes that are different in at least one pair, smallest ANOVA
    p-value first. Each value is a z-score: how far log2(CPM + 1) of the sample
    is from the mean of that gene, in standard deviations. The genes are
    ordered by the group where they are highest, so each group forms a block.
    """
    different = set(pairwise.loc[pairwise["different"] == "yes", "gene"])
    genes = [gene for gene in anova["gene"] if gene in different][:limit]
    samples = [sample for members in groups.values() for sample in members]
    logs = np.log2(cpm.loc[genes, samples] + 1)
    z = logs.sub(logs.mean(axis=1), axis=0).div(logs.std(axis=1), axis=0)
    means = np.array([z[members].mean(axis=1) for members in groups.values()])
    return z.iloc[np.argsort(means.argmax(axis=0), kind="stable")]


def heatmap_plot(table, groups, path):
    """Save a heatmap of the table made by heatmap_table()."""
    rows, columns = table.shape
    fig, ax = plt.subplots(figsize=(max(6, 2.5 + 0.3 * columns), 2 + 0.22 * rows),
                           layout="constrained")
    image = ax.imshow(table, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5,
                      interpolation="nearest")
    ax.set_xticks(range(columns), table.columns, rotation=90, fontsize=7)
    ax.set_yticks(range(rows), table.index, fontsize=7)
    start = 0
    for group, members in groups.items():
        if start:
            ax.axvline(start - 0.5, color="black", linewidth=1.2)
        ax.text(start + (len(members) - 1) / 2, -0.8, group.replace(" ", "\n"),
                ha="center", va="bottom", fontsize=9)
        start += len(members)
    fig.suptitle(f"Top {rows} different genes")
    fig.colorbar(image, ax=ax, shrink=0.6, label="z-score of log2(CPM + 1)")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def top_genes(pair, top):
    """The top different genes of one pair, smallest p-value first."""
    different = pair[pair["different"] == "yes"]
    return different.sort_values("p_value").head(top)


def print_summary(groups, anova, pairwise, fc_cutoff=FOLD_CHANGE_CUTOFF,
                  p_cutoff=P_VALUE_CUTOFF, use_fdr=False, top=10):
    measure = "FDR" if use_fdr else "p"
    print(f"Cutoffs: fold change >= {fc_cutoff} (either direction), {measure} < {p_cutoff}")

    print("\nSamples per group:")
    for group, members in groups.items():
        print(f"  {group:<20}{len(members):>4}")

    tested = anova["anova_p_value"].notna().sum()
    significant = (anova["significant"] == "yes").sum()
    print(f"\nGenes: {len(anova)} total, {tested} tested, "
          f"{significant} significant in the ANOVA ({measure} < {p_cutoff})")

    pairs = list(pairwise.groupby(["group_a", "group_b"], sort=False))
    print(f"\n{'pair':<40}{'different':>10}{'higher A':>10}{'higher B':>10}")
    for (group_a, group_b), pair in pairs:
        different = pair["different"] == "yes"
        up = (different & (pair["log2_fold_change"] > 0)).sum()
        down = (different & (pair["log2_fold_change"] < 0)).sum()
        print(f"{group_a + ' vs. ' + group_b:<40}{different.sum():>10}{up:>10}{down:>10}")

    if top == 0:
        return
    for (group_a, group_b), pair in pairs:
        best = top_genes(pair, top)
        print(f"\nTop {top} different genes: {group_a} vs. {group_b}")
        if best.empty:
            print("  (none)")
            continue
        print(f"  {'gene':<20}{'fold change':>12}{'log2 FC':>9}{'p-value':>11}{'FDR':>11}  higher in")
        for _, row in best.iterrows():
            higher = group_a if row["log2_fold_change"] > 0 else group_b
            print(f"  {row['gene']:<20}{row['fold_change']:>12.2f}{row['log2_fold_change']:>9.2f}"
                  f"{row['p_value']:>11.2e}{row['fdr']:>11.2e}  {higher}")


def check_options(fc_cutoff, p_cutoff, top):
    if fc_cutoff <= 1:
        raise InputError("--fc must be greater than 1")
    if not 0 < p_cutoff <= 1:
        raise InputError("--p must be between 0 and 1")
    if top < 0:
        raise InputError("--top cannot be negative")


def run(counts_path, samples_path, group_column, groups=None, out_dir="results",
        fc_cutoff=FOLD_CHANGE_CUTOFF, p_cutoff=P_VALUE_CUTOFF, use_fdr=False, top=10,
        norm="cpm"):
    """Run the whole analysis and write the output files. Returns the two tables."""
    check_options(fc_cutoff, p_cutoff, top)
    counts = load_counts(counts_path)
    samples = load_samples(samples_path)
    selected = select_groups(counts, samples, group_column, groups)

    # only the samples that are compared, so the others do not affect the size factors
    cpm = normalize(counts[[s for members in selected.values() for s in members]], norm)
    print(f"Normalization: {norm}")
    anova = anova_table(cpm, selected, p_cutoff, use_fdr)
    significant = anova.loc[anova["significant"] == "yes", "gene"]
    pairwise = pairwise_table(cpm, selected, significant, fc_cutoff, p_cutoff, use_fdr)

    plots_dir = os.path.join(out_dir, "plots")
    os.makedirs(plots_dir, exist_ok=True)
    anova.to_csv(os.path.join(out_dir, "anova_results.csv"), index=False)
    pairwise.to_csv(os.path.join(out_dir, "pairwise_results.csv"), index=False)
    for (group_a, group_b), pair in pairwise.groupby(["group_a", "group_b"], sort=False):
        name = f"volcano_{safe_name(group_a)}_vs_{safe_name(group_b)}.png"
        volcano_plot(pair, group_a, group_b, os.path.join(plots_dir, name),
                     fc_cutoff, p_cutoff, use_fdr)

    heatmap_path = os.path.join(out_dir, "heatmap.png")
    table = heatmap_table(cpm, selected, anova, pairwise)
    if len(table):
        heatmap_plot(table, selected, heatmap_path)
    elif os.path.exists(heatmap_path):
        os.remove(heatmap_path)  # from an earlier run, it does not fit these results

    print_summary(selected, anova, pairwise, fc_cutoff, p_cutoff, use_fdr, top)
    if table.empty:
        print("\nNo heatmap, because no gene is different.")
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
    parser.add_argument("--fc", type=float, default=FOLD_CHANGE_CUTOFF,
                        help=f"fold-change cutoff, either direction (default: {FOLD_CHANGE_CUTOFF})")
    parser.add_argument("--p", type=float, default=P_VALUE_CUTOFF,
                        help=f"p-value cutoff (default: {P_VALUE_CUTOFF})")
    parser.add_argument("--use-fdr", action="store_true",
                        help="apply the --p cutoff to the FDR instead of the p-value")
    parser.add_argument("--top", type=int, default=10,
                        help="how many top genes to list per pair (default: 10, 0 = none)")
    parser.add_argument("--norm", choices=NORMALIZATIONS, default="cpm",
                        help="normalization: cpm, or median-ratios as in DESeq2 (default: cpm)")
    args = parser.parse_args(argv)

    try:
        run(args.counts, args.samples, args.group, args.groups, args.out,
            args.fc, args.p, args.use_fdr, args.top, args.norm)
    except (InputError, FileNotFoundError) as error:
        sys.exit(f"Error: {error}")


if __name__ == "__main__":
    main()

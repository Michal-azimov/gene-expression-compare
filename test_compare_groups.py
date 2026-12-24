"""Tests for compare_groups.py. Run with:  pytest -v"""

import os

import numpy as np
import pandas as pd
import pytest

import compare_groups as cg

# Small made-up data set: 4 feeding groups with 3 babies each.
GROUPS = {
    "formula": ["F1", "F2", "F3"],
    "breastfed": ["B1", "B2", "B3"],
    "mixed": ["M1", "M2", "M3"],
    "solids only": ["S1", "S2", "S3"],
}
SAMPLES = [s for members in GROUPS.values() for s in members]
TOTAL = 10_000  # every sample gets the same total, so CPM = count * 100


def make_counts():
    rows = {
        # same count in every sample
        "SAME": [100] * 12,
        # about 4x higher in formula than in all other groups
        "UP_FORMULA": [400, 420, 380, 100, 105, 95, 98, 102, 100, 101, 99, 100],
        # no reads at all
        "ZERO": [0] * 12,
        # random-looking noise, no real difference
        "NOISE": [50, 60, 55, 58, 52, 61, 54, 57, 59, 53, 56, 60],
    }
    counts = pd.DataFrame(rows, index=SAMPLES).T
    counts.loc["FILLER"] = TOTAL - counts.sum(axis=0)
    counts.index.name = "gene"
    return counts


def make_samples():
    return pd.DataFrame({
        "sample": SAMPLES,
        "feeding": [g for g, members in GROUPS.items() for _ in members],
        "delivery": ["C-section", "vaginal"] * 6,
    })


@pytest.fixture
def files(tmp_path):
    """Write the example data to CSV files and return their paths."""
    counts_path = tmp_path / "counts.csv"
    samples_path = tmp_path / "samples.csv"
    make_counts().to_csv(counts_path)
    make_samples().to_csv(samples_path, index=False)
    return counts_path, samples_path, tmp_path


def run_quietly(files, groups=None, column="feeding"):
    counts_path, samples_path, tmp_path = files
    return cg.run(counts_path, samples_path, column, groups, out_dir=tmp_path / "results")


def gene_row(table, gene, **match):
    rows = table[table["gene"] == gene]
    for column, value in match.items():
        rows = rows[rows[column] == value]
    assert len(rows) == 1
    return rows.iloc[0]


# ---------- normalization ----------

def test_cpm_sums_to_one_million():
    counts = pd.DataFrame({"S1": [10, 30, 60], "S2": [1, 1, 998]})
    cpm = cg.to_cpm(counts)
    assert np.allclose(cpm.sum(axis=0), 1_000_000)


def test_cpm_values():
    counts = pd.DataFrame({"S1": [25, 75]})
    assert list(cg.to_cpm(counts)["S1"]) == [250_000, 750_000]


# ---------- ANOVA and pairwise results ----------

def test_same_gene_is_not_significant_or_different(files):
    anova, pairwise = run_quietly(files)
    row = gene_row(anova, "SAME")
    assert row["significant"] == "no"
    assert (pairwise.loc[pairwise["gene"] == "SAME", "different"] == "no").all()
    assert (pairwise.loc[pairwise["gene"] == "SAME", "fold_change"] == 1).all()


def test_gene_higher_in_one_group(files):
    anova, pairwise = run_quietly(files)
    assert gene_row(anova, "UP_FORMULA")["significant"] == "yes"

    with_formula = pairwise[(pairwise["gene"] == "UP_FORMULA")
                            & (pairwise["group_a"] == "formula")]
    assert len(with_formula) == 3
    assert (with_formula["different"] == "yes").all()
    assert (with_formula["log2_fold_change"] > 0).all()

    without_formula = pairwise[(pairwise["gene"] == "UP_FORMULA")
                               & (pairwise["group_a"] != "formula")]
    assert (without_formula["different"] == "no").all()


def test_fold_change_sign_when_group_is_second(files):
    _, pairwise = run_quietly(files, groups=["breastfed", "formula"])
    row = gene_row(pairwise, "UP_FORMULA")
    assert row["group_a"] == "breastfed" and row["group_b"] == "formula"
    assert row["log2_fold_change"] < 0
    assert row["different"] == "yes"


def test_zero_gene_has_no_p_value(files):
    anova, pairwise = run_quietly(files)
    row = gene_row(anova, "ZERO")
    assert np.isnan(row["anova_p_value"])
    assert row["significant"] == "no"
    zero_pairs = pairwise[pairwise["gene"] == "ZERO"]
    assert zero_pairs["p_value"].isna().all()
    assert (zero_pairs["different"] == "no").all()


def test_mean_cpm_columns(files):
    anova, _ = run_quietly(files)
    row = gene_row(anova, "UP_FORMULA")
    assert row["mean_cpm_formula"] == pytest.approx(40_000)  # mean count 400 * 100
    assert row["mean_cpm_breastfed"] == pytest.approx(10_000)


@pytest.mark.parametrize("groups, pairs", [
    (["formula", "breastfed"], 1),
    (["formula", "breastfed", "mixed"], 3),
    (None, 6),  # all 4 groups
])
def test_number_of_pairs(files, groups, pairs):
    _, pairwise = run_quietly(files, groups=groups)
    assert len(pairwise[["group_a", "group_b"]].drop_duplicates()) == pairs


def test_not_different_without_anova_significance():
    cpm = cg.to_cpm(make_counts())
    pairwise = cg.pairwise_table(cpm, GROUPS, significant_genes=[])
    assert (pairwise["different"] == "no").all()


def test_groups_option_uses_only_listed_groups(files):
    anova, pairwise = run_quietly(files, groups=["formula", "mixed"])
    assert set(pairwise["group_a"]) | set(pairwise["group_b"]) == {"formula", "mixed"}
    mean_columns = [c for c in anova.columns if c.startswith("mean_cpm_")]
    assert mean_columns == ["mean_cpm_formula", "mean_cpm_mixed"]


def test_other_grouping_column(files):
    _, pairwise = run_quietly(files, column="delivery")
    assert set(pairwise["group_a"]) | set(pairwise["group_b"]) == {"C-section", "vaginal"}


def test_results_sorted_by_p_value(files):
    anova, _ = run_quietly(files)
    p = anova["anova_p_value"].dropna()
    assert list(p) == sorted(p)
    assert anova["anova_p_value"].isna().iloc[-1]  # missing p-values go last


# ---------- FDR ----------

def test_fdr_never_smaller_than_p_value(files):
    anova, pairwise = run_quietly(files)
    ok = anova["anova_p_value"].notna()
    assert (anova.loc[ok, "anova_fdr"] >= anova.loc[ok, "anova_p_value"]).all()
    ok = pairwise["p_value"].notna()
    assert (pairwise.loc[ok, "fdr"] >= pairwise.loc[ok, "p_value"]).all()


def test_bh_fdr_known_values():
    # worked example: p = 0.01, 0.04, 0.03 with n = 3
    # sorted: 0.01*3/1 = 0.03, 0.03*3/2 = 0.045, 0.04*3/3 = 0.04 -> 0.03, 0.04, 0.04
    fdr = cg.bh_fdr([0.01, 0.04, 0.03])
    assert np.allclose(fdr, [0.03, 0.04, 0.04])


def test_bh_fdr_keeps_missing_values():
    fdr = cg.bh_fdr([0.01, np.nan, 0.02])
    assert np.isnan(fdr[1])
    assert np.allclose(fdr[[0, 2]], [0.02, 0.02])


# ---------- input errors ----------

def write(tmp_path, name, frame, index):
    path = tmp_path / name
    frame.to_csv(path, index=index)
    return path


def test_sample_missing_from_counts(files):
    counts_path, _, tmp_path = files
    samples = pd.concat([make_samples(), pd.DataFrame(
        {"sample": ["X1"], "feeding": ["formula"], "delivery": ["vaginal"]})])
    samples_path = write(tmp_path, "s.csv", samples, index=False)
    with pytest.raises(cg.InputError, match="missing from the counts file: X1"):
        cg.run(counts_path, samples_path, "feeding", out_dir=tmp_path / "r")


def test_sample_missing_from_samples_file(files):
    counts_path, _, tmp_path = files
    samples_path = write(tmp_path, "s.csv", make_samples().iloc[1:], index=False)
    with pytest.raises(cg.InputError, match="missing from the samples file: F1"):
        cg.run(counts_path, samples_path, "feeding", out_dir=tmp_path / "r")


@pytest.mark.parametrize("feeding", ["formula", "breastfed"])  # same group, other group
def test_sample_listed_twice(files, feeding):
    counts_path, _, tmp_path = files
    samples = pd.concat([make_samples(), pd.DataFrame(
        {"sample": ["F1"], "feeding": [feeding], "delivery": ["vaginal"]})])
    samples_path = write(tmp_path, "s.csv", samples, index=False)
    with pytest.raises(cg.InputError, match="listed more than once: F1$"):
        cg.run(counts_path, samples_path, "feeding", out_dir=tmp_path / "r")


def test_unknown_grouping_column(files):
    counts_path, samples_path, tmp_path = files
    with pytest.raises(cg.InputError, match="grouping column 'age' not found"):
        cg.run(counts_path, samples_path, "age", out_dir=tmp_path / "r")


def test_unknown_group(files):
    counts_path, samples_path, tmp_path = files
    with pytest.raises(cg.InputError, match="not found in column 'feeding': juice"):
        cg.run(counts_path, samples_path, "feeding", ["formula", "juice"],
               out_dir=tmp_path / "r")


def test_fewer_than_two_groups(files):
    counts_path, samples_path, tmp_path = files
    with pytest.raises(cg.InputError, match="at least 2 groups"):
        cg.run(counts_path, samples_path, "feeding", ["formula"], out_dir=tmp_path / "r")


def test_group_with_one_sample(files):
    counts_path, _, tmp_path = files
    samples = make_samples()
    samples.loc[samples["sample"] == "M1", "feeding"] = "goat milk"
    samples_path = write(tmp_path, "s.csv", samples, index=False)
    with pytest.raises(cg.InputError, match="'goat milk' has 1 sample"):
        cg.run(counts_path, samples_path, "feeding", out_dir=tmp_path / "r")


def test_negative_count(files):
    _, samples_path, tmp_path = files
    counts = make_counts()
    counts.loc["SAME", "F1"] = -5
    counts_path = write(tmp_path, "c.csv", counts, index=True)
    with pytest.raises(cg.InputError, match="cannot be negative"):
        cg.run(counts_path, samples_path, "feeding", out_dir=tmp_path / "r")


def test_count_not_a_number(files):
    _, samples_path, tmp_path = files
    counts = make_counts().astype(object)
    counts.loc["SAME", "F1"] = "abc"
    counts_path = write(tmp_path, "c.csv", counts, index=True)
    with pytest.raises(cg.InputError, match="must be numbers"):
        cg.run(counts_path, samples_path, "feeding", out_dir=tmp_path / "r")


def test_error_message_from_command_line(files, capsys):
    counts_path, samples_path, _ = files
    with pytest.raises(SystemExit) as exit_info:
        cg.main([str(counts_path), str(samples_path), "--group", "age"])
    assert "Error: grouping column 'age' not found" in str(exit_info.value)


# ---------- cutoff options ----------

def test_fold_change_cutoff(files):
    # UP_FORMULA is about 4x higher, so it is different at --fc 2 but not at --fc 5
    _, pairwise = run_quietly(files, groups=["formula", "breastfed"])
    assert gene_row(pairwise, "UP_FORMULA")["different"] == "yes"
    counts_path, samples_path, tmp_path = files
    _, pairwise = cg.run(counts_path, samples_path, "feeding", ["formula", "breastfed"],
                         out_dir=tmp_path / "r", fc_cutoff=5)
    assert gene_row(pairwise, "UP_FORMULA")["different"] == "no"


def test_p_value_cutoff(files):
    counts_path, samples_path, tmp_path = files
    anova, pairwise = cg.run(counts_path, samples_path, "feeding",
                             out_dir=tmp_path / "r", p_cutoff=1e-30)
    assert (anova["significant"] == "no").all()
    assert (pairwise["different"] == "no").all()


def test_use_fdr(files):
    counts_path, samples_path, tmp_path = files
    anova, pairwise = cg.run(counts_path, samples_path, "feeding",
                             out_dir=tmp_path / "r", use_fdr=True)
    expected = np.where(anova["anova_fdr"] < 0.05, "yes", "no")
    assert list(anova["significant"]) == list(expected)
    different = pairwise[pairwise["different"] == "yes"]
    assert (different["fdr"] < 0.05).all()


def test_use_fdr_is_stricter():
    # p = 0.04 passes the plain p < 0.05 cutoff, but its FDR does not
    fdr = cg.bh_fdr([0.04, 0.5, 0.9])
    assert fdr[0] > 0.05  # 0.04 * 3 / 1 = 0.12, so not significant with --use-fdr


@pytest.mark.parametrize("option, message", [
    ({"fc_cutoff": 1}, "--fc must be greater than 1"),
    ({"fc_cutoff": 0.5}, "--fc must be greater than 1"),
    ({"p_cutoff": 0}, "--p must be between 0 and 1"),
    ({"p_cutoff": 1.5}, "--p must be between 0 and 1"),
    ({"top": -1}, "--top cannot be negative"),
])
def test_invalid_options(files, option, message):
    counts_path, samples_path, tmp_path = files
    with pytest.raises(cg.InputError, match=message):
        cg.run(counts_path, samples_path, "feeding", out_dir=tmp_path / "r", **option)


def test_options_from_command_line(files, capsys):
    counts_path, samples_path, tmp_path = files
    cg.main([str(counts_path), str(samples_path), "--group", "feeding",
             "--fc", "2", "--p", "0.01", "--use-fdr", "--out", str(tmp_path / "r")])
    assert "fold change >= 2.0 (either direction), FDR < 0.01" in capsys.readouterr().out


# ---------- top genes ----------

def test_top_genes_are_listed(files, capsys):
    run_quietly(files, groups=["formula", "breastfed"])
    output = capsys.readouterr().out
    assert "Top 10 different genes: formula vs. breastfed" in output
    top_section = output.split("Top 10 different genes")[1]
    assert "UP_FORMULA" in top_section
    assert "formula" in top_section.split("UP_FORMULA")[1].splitlines()[0]  # higher in formula


def test_top_genes_none_found(files, capsys):
    run_quietly(files, groups=["breastfed", "mixed"])
    assert "(none)" in capsys.readouterr().out


def test_top_zero_hides_the_lists(files, capsys):
    counts_path, samples_path, tmp_path = files
    cg.run(counts_path, samples_path, "feeding", out_dir=tmp_path / "r", top=0)
    assert "Top" not in capsys.readouterr().out


def test_top_genes_limit_and_order():
    pair = pd.DataFrame({
        "gene": ["G1", "G2", "G3", "G4"],
        "p_value": [0.03, 0.001, 0.2, 0.01],
        "different": ["yes", "yes", "no", "yes"],
    })
    assert list(cg.top_genes(pair, 2)["gene"]) == ["G2", "G4"]


# ---------- output files ----------

def test_output_files_are_created(files):
    counts_path, samples_path, tmp_path = files
    out = tmp_path / "out"
    cg.main([str(counts_path), str(samples_path), "--group", "feeding", "--out", str(out)])

    assert (out / "anova_results.csv").exists()
    assert (out / "pairwise_results.csv").exists()
    plots = sorted(os.listdir(out / "plots"))
    assert len(plots) == 6
    assert "volcano_formula_vs_solids_only.png" in plots


def test_terminal_summary(files, capsys):
    run_quietly(files)
    output = capsys.readouterr().out
    assert "formula vs. breastfed" in output
    assert "significant in the ANOVA" in output


# ---------- example files ----------

@pytest.mark.parametrize("column, pair, genes", [
    ("feeding", ("formula", "breastfed"), range(1, 21)),
    ("delivery", ("C-section", "vaginal"), range(31, 41)),
])
def test_example_files(tmp_path, column, pair, genes):
    example = os.path.join(os.path.dirname(os.path.abspath(__file__)), "example")
    _, pairwise = cg.run(os.path.join(example, "counts.csv"),
                         os.path.join(example, "samples.csv"),
                         column, out_dir=str(tmp_path / "out"))
    rows = pairwise[(pairwise["group_a"] == pair[0]) & (pairwise["group_b"] == pair[1])]
    different = set(rows.loc[rows["different"] == "yes", "gene"])
    # the genes that were made different on purpose (see README)
    assert {f"GENE{i:03d}" for i in genes} <= different


# ---------- repeated gene names ----------

def test_repeated_gene_names_are_numbered(tmp_path, capsys):
    path = tmp_path / "c.csv"
    path.write_text("gene,S1\nA,1\nB,2\nA,3\nA,4\n")
    counts = cg.load_counts(path)
    assert counts["S1"].to_dict() == {"A": 1, "B": 2, "A (2)": 3, "A (3)": 4}
    assert "1 gene name(s) appear more than once: A." in capsys.readouterr().err


def test_repeated_gene_does_not_borrow_significance(files):
    _, samples_path, tmp_path = files
    counts = make_counts()
    high = counts.index[(counts[GROUPS["formula"]].mean(axis=1)
                         > 3 * counts[GROUPS["mixed"]].mean(axis=1))][0]
    counts = pd.concat([counts, counts.loc[["SAME"]].rename(index={"SAME": high})])
    counts_path = write(tmp_path, "c.csv", counts, index=True)
    anova, _ = cg.run(counts_path, samples_path, "feeding", out_dir=tmp_path / "r")
    assert gene_row(anova, high)["significant"] == "yes"
    assert gene_row(anova, f"{high} (2)")["significant"] == "no"


# ---------- heatmap ----------

def example_heatmap(tmp_path, limit=30):
    example = os.path.join(os.path.dirname(os.path.abspath(__file__)), "example")
    counts = cg.load_counts(os.path.join(example, "counts.csv"))
    samples = cg.load_samples(os.path.join(example, "samples.csv"))
    groups = cg.select_groups(counts, samples, "feeding")
    cpm = cg.to_cpm(counts)
    anova = cg.anova_table(cpm, groups)
    significant = anova.loc[anova["significant"] == "yes", "gene"]
    pairwise = cg.pairwise_table(cpm, groups, significant)
    return cg.heatmap_table(cpm, groups, anova, pairwise, limit), groups


def test_heatmap_table(tmp_path):
    table, groups = example_heatmap(tmp_path)
    assert list(table.columns) == [s for members in groups.values() for s in members]
    assert len(table) == 30
    assert np.allclose(table.mean(axis=1), 0)
    assert np.allclose(table.std(axis=1), 1)
    # genes made higher in formula come before the ones made higher in breastfed
    order = list(table.index)
    assert order.index("GENE001") < order.index("GENE011")


def test_heatmap_limit(tmp_path):
    table, _ = example_heatmap(tmp_path, limit=5)
    assert len(table) == 5


def test_heatmap_file(files, capsys):
    counts_path, samples_path, tmp_path = files
    out = tmp_path / "r"
    cg.run(counts_path, samples_path, "feeding", out_dir=out)
    assert (out / "heatmap.png").exists()
    # no gene passes this cutoff, so the old heatmap must not stay
    cg.run(counts_path, samples_path, "feeding", out_dir=out, fc_cutoff=1000)
    assert not (out / "heatmap.png").exists()
    assert "No heatmap" in capsys.readouterr().out


# ---------- median-of-ratios normalization ----------

def test_size_factors_follow_depth():
    # S2 is S1 sequenced 4 times deeper; ZERO cannot be used
    counts = pd.DataFrame({"S1": [10, 20, 30, 0], "S2": [40, 80, 120, 5]},
                          index=["A", "B", "C", "ZERO"])
    factors, genes_used = cg.size_factors(counts)
    assert genes_used == 3
    assert factors["S1"] == pytest.approx(0.5)
    assert factors["S2"] == pytest.approx(2)
    normalized = cg.to_median_ratios(counts)
    assert np.allclose(normalized["S1"][:3], normalized["S2"][:3])
    assert normalized.sum(axis=0).mean() == pytest.approx(1_000_000)


def test_median_ratios_corrects_library_composition(tmp_path):
    """One very high gene in group a must not make the other genes look lower."""
    samples = ["a1", "a2", "a3", "b1", "b2", "b3"]
    noise = [1.00, 1.02, 0.98, 1.01, 0.99, 1.00]
    counts = pd.DataFrame({s: [100 * (g + 1) * n for g in range(20)]
                           for s, n in zip(samples, noise)},
                          index=[f"SAME{g}" for g in range(20)])
    counts.loc["HUGE"] = [40_000, 41_000, 39_000, 1_000, 1_020, 980]
    counts = counts.round().astype(int)
    counts.index.name = "gene"
    counts_path = write(tmp_path, "c.csv", counts, index=True)
    samples_path = write(tmp_path, "s.csv", pd.DataFrame(
        {"sample": samples, "group": ["a"] * 3 + ["b"] * 3}), index=False)

    def different(norm):
        _, pairwise = cg.run(counts_path, samples_path, "group",
                             out_dir=tmp_path / norm, norm=norm)
        return set(pairwise.loc[pairwise["different"] == "yes", "gene"])

    assert len(different("cpm")) == 21  # every gene, 20 of them wrongly
    assert different("median-ratios") == {"HUGE"}


def test_median_ratios_needs_a_gene_in_every_sample():
    counts = pd.DataFrame({"S1": [1, 0], "S2": [0, 1]}, index=["A", "B"])
    with pytest.raises(cg.InputError, match="every sample"):
        cg.normalize(counts, "median-ratios")


def test_unknown_normalization():
    with pytest.raises(cg.InputError, match="unknown normalization"):
        cg.normalize(make_counts(), "tpm")


def test_norm_option_on_the_example(tmp_path, capsys):
    example = os.path.join(os.path.dirname(os.path.abspath(__file__)), "example")
    cg.main([os.path.join(example, "counts.csv"), os.path.join(example, "samples.csv"),
             "--group", "feeding", "--norm", "median-ratios", "--out", str(tmp_path)])
    assert "Normalization: median-ratios" in capsys.readouterr().out
    pairwise = pd.read_csv(tmp_path / "pairwise_results.csv")
    found = set(pairwise.loc[pairwise["different"] == "yes", "gene"])
    assert {f"GENE{i:03d}" for i in range(1, 31)} <= found

# Gene Expression Group Comparison

A command-line program that compares gene expression between groups of
babies, using RNA-seq read counts, and finds the genes that differ between
the groups.

My lab work is on baby stool samples. A common question is whether gene
expression is different between groups of babies, for example by feeding
type (formula, breastfed, mixed, solids only) or by delivery mode
(C-section vs. vaginal birth). This program answers that question for two
or more groups.

## Input

The program reads two CSV files.

### 1. Counts file (`counts.csv`)

One row per gene and one column per sample, with raw read counts (whole
numbers). The first column is the gene name.

```
gene,S01,S02,S03,S04,S05,S06
GENE_A,120,98,15,22,60,55
GENE_B,0,3,1,0,2,1
GENE_C,560,610,590,575,600,580
```

### 2. Samples file (`samples.csv`)

One row per sample. It must have a `sample` column whose values match the
column names in the counts file, and one or more grouping columns.

```
sample,delivery,feeding
S01,C-section,formula
S02,C-section,breastfed
S03,vaginal,mixed
S04,vaginal,mixed
S05,vaginal,formula
S06,C-section,breastfed
```

When running the program, the user chooses the grouping column (for example
`feeding`). By default all groups in that column are compared. The user can
also list only some of the groups (for example only `formula` and
`breastfed`); samples in other groups are then ignored.

The program stops with a clear error message if:

- a sample in the samples file is missing from the counts file, or the other way around
- a sample is listed more than once in the samples file
- the grouping column, or a group the user listed, does not exist
- there are fewer than 2 groups to compare
- a group has fewer than 2 samples (the statistical tests need at least 2 per group)
- a count is negative or not a number

If a gene name appears more than once in the counts file, the program prints a
warning and numbers the repeats (`GENE`, `GENE (2)`, ...), so that each row is
tested separately.

## What it does

1. **Normalizes** the read counts of each sample to counts per million (CPM):
   `CPM = count / total counts of the sample × 1,000,000`.
   This makes samples with different sequencing depth comparable.
   Another method can be chosen, see [Normalization](#normalization).
2. **Keeps all genes**, including genes with very few reads.
3. **All groups at once.** For each gene:
   - the mean CPM in each group
   - a **p-value from a one-way ANOVA** on the CPM values of all the groups.
     It asks: is this gene different in *at least one* group?
   - an **adjusted p-value** (FDR) using the Benjamini–Hochberg method,
     because testing thousands of genes gives some p < 0.05 results by chance
   - the gene is **significant** if the ANOVA p-value is **< 0.05**
     (both the cutoff and p-value vs. FDR can be changed, see
     [Cutoff options](#cutoff-options))
4. **Every pair of groups.** For each pair (for example formula vs. breastfed,
   formula vs. mixed, ...; 4 groups give 6 pairs) and each gene:
   - the **fold change** = (mean CPM A + 1) / (mean CPM B + 1).
     The `+ 1` avoids dividing by zero for genes with no reads in one group.
   - the **log2 fold change** (positive = higher in group A, negative = higher in group B)
   - a **p-value** from Welch's t-test on the CPM values of the two groups
     (Welch's version does not assume the groups have the same variance)
   - an **FDR** adjusted p-value (Benjamini–Hochberg, within each pair)
   - the gene is **different** in this pair if **all** of these are true:
     - it is significant in the ANOVA (step 3)
     - the fold change is at least **1.5** in either direction
       (fold change ≥ 1.5 or ≤ 1/1.5)
     - the pairwise p-value is **< 0.05**

   The pairwise numbers are calculated for all genes so the volcano plots
   show every gene, but only ANOVA-significant genes can be marked different.

### Normalization

- `--norm cpm` (default) divides by the total counts of the sample. If a few
  genes are very high in one group, they take a large part of the total, and all
  the other genes in that group look lower than they really are.
- `--norm median-ratios` corrects for this with the median-of-ratios method of
  [DESeq2](https://doi.org/10.1186/s13059-014-0550-8). Each count is divided by
  the geometric mean of its gene over the compared samples, and the median of
  these ratios is the size factor of the sample. It assumes that most genes do
  not change between the groups.

`median-ratios` can only use genes with reads in every compared sample. The
program prints how many there are, and stops with an error if there are none.
The normalized values are put on the same scale as CPM (1,000,000 per sample on
average), so the `mean_cpm` columns keep their names. Only the normalization is
taken from DESeq2: the tests are still the ANOVA and Welch's t-test.

### Cutoff options

The default cutoffs are fold change ≥ 1.5 and p < 0.05. They can be changed
when running the program:

- `--fc 2` uses a fold change of at least 2 (either direction) instead of 1.5.
- `--p 0.01` uses 0.01 instead of 0.05.
- `--use-fdr` applies the p cutoff to the **FDR** instead of the plain
  p-value, in both the ANOVA and the pairwise step. This is stricter and
  gives fewer false positives when testing thousands of genes.

Genes whose values are identical in every sample (for example all zero) get
no p-value and are never significant or different.

With exactly 2 groups there is only one pair, and the program still runs
both steps.

## Output

1. **`anova_results.csv`**: one row per gene, sorted by ANOVA p-value
   (smallest first):

   | Column | Meaning |
   |---|---|
   | `gene` | Gene name |
   | `mean_cpm_<group>` | Mean CPM in each group (one column per group) |
   | `anova_p_value` | One-way ANOVA p-value |
   | `anova_fdr` | Benjamini–Hochberg adjusted p-value |
   | `significant` | `yes` or `no` |

2. **`pairwise_results.csv`**: one row per gene per pair, sorted by pair and
   then by p-value:

   | Column | Meaning |
   |---|---|
   | `gene` | Gene name |
   | `group_a`, `group_b` | The two groups in this pair |
   | `mean_cpm_a`, `mean_cpm_b` | Mean CPM in each group |
   | `fold_change` | (mean A + 1) / (mean B + 1) |
   | `log2_fold_change` | log2 of the fold change |
   | `p_value` | Welch's t-test p-value |
   | `fdr` | Benjamini–Hochberg adjusted p-value |
   | `different` | `yes` or `no` |

3. **Volcano plots**, one PNG per pair, in a `plots/` folder, named for
   example `volcano_formula_vs_breastfed.png`. Each plot has the log2 fold
   change on the x-axis and −log10 p-value on the y-axis (−log10 FDR with
   `--use-fdr`). Genes marked different are highlighted in color, with dashed
   lines at the fold-change and p-value cutoffs. The title names the two groups.

4. **Heatmap** (`heatmap.png`): up to 30 genes that are different in at least
   one pair (smallest ANOVA p-value first), one row per gene and one column per
   sample. Red means the gene is higher in this sample than its own average, and
   blue means lower (z-score of log2(CPM + 1)). Genes that are highest in the
   same group are placed together. It is not made if no gene is different.

   The heatmap of the example files, by feeding group:

   ![Heatmap of the top 30 different genes in the example data](example/heatmap.png)

5. A **summary in the terminal**:
   - the cutoffs that were used
   - how many samples are in each group
   - how many genes were tested and how many are significant in the ANOVA
   - a table with one row per pair: how many genes are different, higher in
     group A, and higher in group B
   - for each pair, the **top 10 different genes** (smallest p-value first),
     with fold change, log2 fold change, p-value, FDR and the group where the
     gene is higher. Use `--top` to list a different number.

   Example (made-up data):

   ```
   Top 5 different genes: formula vs. breastfed
     gene                 fold change  log2 FC    p-value        FDR  higher in
     GENE0030                    0.26    -1.94   2.41e-20   4.82e-17  breastfed
     GENE0033                    0.27    -1.90   3.09e-16   2.43e-13  breastfed
     GENE0034                    0.28    -1.86   3.64e-16   2.43e-13  breastfed
   ```

## How to run

You need [Python](https://www.python.org/downloads/) 3 and
[Git](https://git-scm.com/downloads). Download the project:

```
git clone https://github.com/Michal-azimov/gene-expression-compare.git
cd gene-expression-compare
```

Without Git, you can click **Code** > **Download ZIP** on the GitHub page and
unzip it. Then open a terminal in the project folder.

Install the packages once:

```
pip install -r requirements.txt
```

**Try it with the example files** (simulated data, see [Data](#data)):

```
python compare_groups.py example/counts.csv example/samples.csv --group feeding
```

This prints the summary and saves the tables, volcano plots and heatmap in `results/`.
Use `--group delivery` to compare C-section with vaginal birth instead.

With your own files, compare all feeding groups:

```
python compare_groups.py counts.csv samples.csv --group feeding
```

Compare only some groups:

```
python compare_groups.py counts.csv samples.csv --group feeding --groups formula breastfed mixed
```

Stricter cutoffs: fold change ≥ 2 and FDR < 0.05:

```
python compare_groups.py counts.csv samples.csv --group feeding --fc 2 --use-fdr
```

Optional arguments:

| Argument | Default | Meaning |
|---|---|---|
| `--groups` | all groups in the column | Which groups to compare (at least 2). Group names with spaces go in quotes, e.g. `"solids only"` |
| `--out` | `results` | Folder for the CSV files and the `plots/` folder |
| `--fc` | `1.5` | Fold-change cutoff, in either direction. Must be greater than 1 |
| `--p` | `0.05` | p-value cutoff. Must be between 0 and 1 |
| `--use-fdr` | off | Apply the `--p` cutoff to the FDR instead of the p-value |
| `--norm` | `cpm` | Normalization: `cpm` or `median-ratios`, see [Normalization](#normalization) |
| `--top` | `10` | How many top different genes to list for each pair (`0` = none) |

Run the tests:

```
pytest -v
```

## Files

| File | What it is |
|---|---|
| [`compare_groups.py`](compare_groups.py) | The program |
| [`test_compare_groups.py`](test_compare_groups.py) | The tests (pytest), with a small made-up data set built inside the test file |
| [`example/counts.csv`](example/counts.csv), [`example/samples.csv`](example/samples.csv) | Example input files with simulated data |
| [`example/heatmap.png`](example/heatmap.png) | The heatmap made from the example files |
| [`requirements.txt`](requirements.txt) | Python packages needed: pandas, numpy, scipy, matplotlib, pytest |

## Data

The repository does not include real data, because real patient data must not
be put in a public repository. To analyze real data, use your own counts and
samples files in the format described above.

The files in [`example/`](example/) are **simulated** with random numbers and
do not come from any real baby. They have 300 genes and 20 samples (5 in each
feeding group, 10 in each delivery group). Some genes were made different on
purpose, so the program has something to find:

| Genes | Higher in |
|---|---|
| `GENE001`–`GENE010` | formula (4×) |
| `GENE011`–`GENE020` | breastfed (4×) |
| `GENE021`–`GENE025` | mixed (3×) |
| `GENE026`–`GENE030` | solids only (3×) |
| `GENE031`–`GENE040` | C-section (3×) |

`GENE298`–`GENE300` have no reads in any sample. The other genes have no real
difference, so if one of them is marked different it is a false positive.

## How I will know it works

Tests (with `pytest`) check that:

- CPM values of each sample add up to 1,000,000.
- `--norm median-ratios` gives the right size factors. When one gene is very high
  in one group, it marks only that gene as different, while CPM also marks the
  genes that did not change.
- A gene with the same counts in all groups is not significant and not different.
- A gene that is 4× higher in one group than in all others is significant in
  the ANOVA and different in each pair with that group, with the right sign
  of the log2 fold change.
- A gene with all zero counts gets no p-value and is not significant.
- The number of pairs is right (3 groups → 3 pairs, 4 groups → 6 pairs).
- A gene that differs in a pair but is not significant in the ANOVA is not
  marked different.
- `--groups` uses only the listed groups.
- The FDR values are never smaller than the p-values.
- Each input error listed above stops the program with a clear message.
- Running the program creates both CSV files and one volcano plot per pair.
- `--fc`, `--p` and `--use-fdr` change which genes are significant and
  different, and invalid values stop the program with a clear message.
- The files in `example/` run, and the genes made different on purpose are found.
- Repeated gene names are numbered and do not share their results.
- The heatmap has the right samples and genes, and an old heatmap is removed
  when no gene is different.
- The top-genes list shows the different genes with the smallest p-values
  first, the right "higher in" group, `(none)` when no gene is different,
  and nothing with `--top 0`.

## Prompts I used

1. I asked the AI for project ideas based on my lab work with baby stool samples.
2. I chose: *"Idea 3, group comparison: compare two groups of babies, such as
   C-section vs. vaginal birth or breastfed vs. formula-fed. For each gene,
   calculate the fold change between the groups and a p-value from a t-test,
   and list the genes that differ most."*
3. I decided: RNA-seq read counts as input, the groups are chosen when
   running, a gene is different at fold change ≥ 1.5 and p < 0.05, output as
   CSV files and volcano plots, keep all genes, also report FDR, and no
   example data in the repository.
4. i wrote README file and asked the AI to review it.
5. *"Pay attention that there might be more than 2 groups, for example formula
   feeding, breastfeeding, mix, solids only."* I chose to compare all groups
   at once with an ANOVA and then every pair of groups.
6. The AI created this repository, pushed the README
   first, and then generated `compare_groups.py`, the tests and
   `requirements.txt` from it. All 28 tests pass. It also ran the program on a
   larger simulated data set (2,000 genes, 4 feeding groups, some genes made
   different on purpose, not included in the repository) to check that those
   genes are found and that the volcano plots look right.
7. The AI suggested four improvements and I chose
   two:
   - list the top different genes for each pair in the terminal, because my
     original idea was to "list the genes that differ most", and the summary
     only counted them
   - make the cutoffs options (`--fc`, `--p`, `--use-fdr`), keeping my values
     (1.5 and 0.05) as the defaults

   The AI added both, with tests (now 42, all passing), and updated this README.
8. A student suggested in an
   [issue](https://github.com/Michal-azimov/gene-expression-compare/issues/1)
   to add example input files. I asked the AI to reply and to add the files. It
   simulated the data in `example/`, added tests that run it, and fixed the
   example table in this README (it had only one sample in two of the feeding
   groups, so the program stopped with an error).
9. Another student reported in an
   [issue](https://github.com/Michal-azimov/gene-expression-compare/issues/2)
   that a sample listed twice in the samples file was counted twice, with no
   warning. I asked the AI to answer and fix it. The program now stops with an
   error, using the check suggested in the issue, and tests cover it.
10. For the day 9 assignment I asked the AI to continue building the project. It
    added the heatmap and the handling of repeated gene names, with tests.
11. A student suggested in an
    [issue](https://github.com/Michal-azimov/gene-expression-compare/issues/3)
    to add a normalization that corrects for library composition. I asked the AI
    to answer it. It added `--norm median-ratios`, with tests, and kept CPM as
    the default.

## About

Written by Michal Azimov as part of the course
[Programming in Python using AI](https://github.com/Code-Maven/wis-python-course-2026-10)
at the Weizmann Institute of Science.

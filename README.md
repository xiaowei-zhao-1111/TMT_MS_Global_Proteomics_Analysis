# TMT Global Proteomics Analysis

R scripts for end-to-end analysis of tandem mass tag (TMT) global proteomics data exported from Thermo Fisher **Proteome Discoverer (PD)**.

The pipeline covers preprocessing, differential abundance analysis, volcano plots, and heatmaps. It supports any number of groups and pairwise comparisons, with a paired design as the default.

---

## Pipeline overview

```
preprocess_global.R
      ↓  Global_<comparison>_log2.csv
diff_abundance.R
      ↓  results_total_proteins.csv
volcano_plots.R
      ↓  TP_results_*_pos/neg_*.csv
heatmap.R
```

Run the scripts in the order shown above. Each script reads outputs from the previous one.

---

## Input format

A single Excel file exported from Proteome Discoverer with **two sheets**:

| Sheet | Contents |
|---|---|
| `Proteins` | Protein-level abundance table. Must contain an `Accession` column, `Gene Symbol` column, `Description` column, and `Abundance <channel>` columns. |
| `Sample Codes` | TMT channel–to–sample mapping with columns `TMT` (channel code, e.g. `126`, `127N`) and `Sample Name`. |

Sample names are automatically cleaned before use:

- Spaces → underscores
- `+` → removed
- Consecutive underscores → single underscore
- Trailing underscore → removed

---

## Sample naming convention

Samples must follow the pattern `<GroupLabel>_Replicate_<N>`, for example:

```
Control_Replicate_1
Control_Replicate_2
Control_Replicate_3
Treatment_Replicate_1
Treatment_Replicate_2
Treatment_Replicate_3
```

The pipeline strips `_Replicate_<N>` to recover the group label for normalization, PCA grouping, and differential analysis.

---

## Paired design

The differential analysis uses a **paired limma approach**: for each protein, the per-replicate log₂ difference (Treatment_Replicate_N − Control_Replicate_N) is computed, and an intercept-only limma model tests whether the mean difference is non-zero. This is equivalent to a moderated paired t-test.

**Pairing is implicit in the replicate index.** `Replicate_1` in one group is paired with `Replicate_1` in the other group. Ensure that replicate indices reflect the actual pairing in your experimental design.

---

## Dependencies

Install required R packages:

```r
install.packages(c("readxl", "ggplot2", "factoextra", "ggrepel",
                   "limma", "dplyr", "tidyr", "tibble", "stringr",
                   "pheatmap", "RColorBrewer", "grid", "gtable"))
```

`limma` is a Bioconductor package:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("limma")
```

---

## Configuration

Each script has a clearly marked `USER CONFIGURATION` section near the top. Edit only that section for each new project — the analysis logic does not need to change.

### Key parameters

**`preprocess_global.R`**
- `file_path` — path to the PD Excel export
- `out_dir` — output directory for all results
- `comparisons` — named list of pairwise comparisons; each entry specifies `group_A` (condition, numerator) and `group_B` (reference, denominator) replicate vectors
- `group_colors` — named color vector for PCA plots (one entry per group label)

**`diff_abundance.R`**
- `out_dir`, `file_path` — same as above
- `comparisons` — list with `name`, `group1` (reference), and `group2` (condition); `name` must match the list names used in `preprocess_global.R`
- `group_order` — group label order for sample columns in the output CSV

**`volcano_plots.R`**
- `out_dir`
- `pval_cutoff`, `fc_threshold`, `n_labels` — significance thresholds and label count
- `comparisons` — list with `group1` and `group2` matching `diff_abundance.R`

**`heatmap.R`**
- `out_dir`
- `N` — number of top proteins per direction to display
- `pdf_height`, `fc_threshold`
- `comparisons` — same as `volcano_plots.R`

---

## Outputs

| File | Script | Description |
|---|---|---|
| `Global_normalized.csv` | preprocess | Median-normalized abundance matrix (all samples) |
| `Global_<comparison>_log2.csv` | preprocess | Log₂ abundance matrix per comparison (filtered, imputed) |
| `PCA_<comparison>.pdf` | preprocess | PCA plot per comparison |
| `preprocess_global_summary.csv` | preprocess | Protein counts per step |
| `preprocess_global.log` | preprocess | Full log of all preprocessing steps |
| `results_total_proteins.csv` | diff | limma results merged with annotations and log₂ values |
| `volcano_plot_TP_*.pdf` | volcano | Volcano plot per comparison |
| `TP_results_*_pos_*.csv` | volcano | Upregulated significant hits |
| `TP_results_*_neg_*.csv` | volcano | Downregulated significant hits |
| `heatmap_*.pdf` | heatmap | Ordered heatmap (group1 \| group2) |
| `heatmap_*_clustered.pdf` | heatmap | Hierarchically clustered heatmap |

---

## Statistical method

- **Normalization**: median normalization per sample (each sample divided by its median)
- **Missing value handling**: proteins with ≥ 60% missing values across the pooled comparison samples are removed; remaining missing values are imputed with half the global minimum (pseudocount)
- **Transformation**: log₂
- **Differential analysis**: intercept-only limma on per-replicate log₂ differences (paired moderated t-test); multiple testing correction by Benjamini–Hochberg (BH)
- **Volcano thresholds**: unadjusted P < 0.05 and |log₂FC| > log₂(1.5) (adjustable)
- **Heatmap**: z-score scaling per protein; top N hits per direction ranked by unadjusted P-value

---

## License

MIT License. See [LICENSE](LICENSE) for details.

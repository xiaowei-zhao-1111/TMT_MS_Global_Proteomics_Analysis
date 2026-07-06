## ============================================================
## TMT-MS Global Proteomics — Preprocessing Pipeline
## ============================================================
## Designed for Thermo Fisher Proteome Discoverer (PD) output from TMT experiments.
## Output exported as Excel (.xlsx) with two sheets:
##   "Proteins"      — protein abundance table (one row per protein)
##   "Sample Codes"  — TMT channel-to-sample name mapping
##
## Pipeline steps:
##   1.  Load data sheets from Excel
##   2.  Extract Gene_Symbol_New from Descriptions (GN= field)
##   3.  Build TMT channel -> sample name lookup
##   4.  Extract and rename abundance columns
##   5.  Build protein × sample matrix (Accession as row names)
##   6.  Convert zeros to NA
##   7.  Median normalization per sample
##   8.  Define pairwise comparisons
##   9.  Per-comparison feature removal (>= 60% missing)
##   10. Compute global minimum and pseudocount
##   11. Impute remaining NAs with pseudocount
##   12. Log2 transformation
##   13. PCA plots (one PDF per comparison)
##   14. Write CSV outputs
##
## Run order: 1-preprocess_global.R -> 2-diff_abundance.R ->
##            3-volcano_plots.R -> 4-heatmap.R
## ============================================================

library(readxl)
library(stringr)
library(ggplot2)
library(factoextra)
library(ggrepel)

## ══════════════════════════════════════════════════════════════
##  USER CONFIGURATION — edit this section for each new project
## ══════════════════════════════════════════════════════════════

## Path to TMT-MS global proteomics Excel export
file_path <- "/path/to/your/TMT_MS_global_proteomics_data.xlsx"

## Directory for all outputs (CSVs, PDFs, log file)
out_dir  <- "/path/to/your/output_directory"
log_path <- file.path(out_dir, "preprocess_global.log")

## ── Pairwise comparisons ─────────────────────────────────────
##
## Paired design: Replicate_N in group_A is paired with
## Replicate_N in group_B. Keep replicate indices consistent
## across both lists (position 1 paired with position 1, etc.).
##
## group_A = condition of interest (numerator in logFC)
## group_B = reference / control   (denominator in logFC)
##
## Names in group_A / group_B must exactly match the cleaned
## sample names derived from the "Sample Name" column of the
## "Sample Codes" sheet.  Cleaning rules applied automatically:
##   spaces              -> underscores
##   "+"                 -> removed
##   consecutive "__"    -> single "_"
##   trailing "_"        -> removed
##
## Example: 2-group paired design (3 pairs).
## Replace group names and replicate labels with your own.

comparisons <- list(
  Treatment_vs_Control = list(
    group_A = c("Treatment_Replicate_1",
                "Treatment_Replicate_2",
                "Treatment_Replicate_3"),
    group_B = c("Control_Replicate_1",
                "Control_Replicate_2",
                "Control_Replicate_3")
  )
)

## ── PCA color palette ─────────────────────────────────────────
## One entry per unique group label (sample name with _Replicate_N stripped).
## Names must match the group labels exactly.

group_colors <- c(
  Control   = "#1f77b4",
  Treatment = "#ff7f0e"
)

## ══════════════════════════════════════════════════════════════
##  END OF USER CONFIGURATION
## ══════════════════════════════════════════════════════════════

sink(log_path, split = TRUE)

cat("================================================================\n")
cat(" TMT-MS Global Proteomics — Preprocessing Pipeline\n")
cat(" Input  :", basename(file_path), "\n")
cat(" Script : preprocess_global.R\n")
cat(" Date   :", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("================================================================\n\n")

## ── STEP 1: Load sheets ──────────────────────────────────────────────────────
cat("── STEP 1: Load data ───────────────────────────────────────────────────\n")

prot_raw <- read_excel(file_path, sheet = "Proteins")
meta     <- read_excel(file_path, sheet = "Sample Codes")

cat("  Proteins sheet    :", nrow(prot_raw), "rows x", ncol(prot_raw), "columns\n")
cat("  Sample Codes sheet:", nrow(meta),     "rows x", ncol(meta),     "columns\n\n")

## ── STEP 2: Extract Gene_Symbol_New from Descriptions (GN= field) ────────────
cat("── STEP 2: Extract Gene_Symbol_New from Descriptions ───────────────────\n")

gn <- str_extract_all(prot_raw$Description, "(?<=GN=)[^ ]+")
prot_raw$Gene_Symbol_New <- ifelse(
  !is.na(prot_raw$`Gene Symbol`),
  prot_raw$`Gene Symbol`,
  ifelse(
    lengths(gn) > 0,
    sapply(gn, paste, collapse = ";"),
    str_extract(prot_raw$Description, "^[^=]+?(?= OS=)")
  )
)
cat(sprintf("  Gene_Symbol_New NAs: %d\n", sum(is.na(prot_raw$Gene_Symbol_New))))

prot_annot <- prot_raw[, c("Accession", "Gene Symbol", "Gene_Symbol_New",
                            "Description", "Coverage [%]",
                            "# Peptides", "# Unique Peptides", "MW [kDa]")]
names(prot_annot)[names(prot_annot) == "Gene Symbol"] <- "Gene_Symbol"
cat(sprintf("  Annotation columns: %s\n\n",
            paste(colnames(prot_annot)[-1], collapse = ", ")))

## ── STEP 3: Build TMT → sample name lookup ───────────────────────────────────
cat("── STEP 3: TMT channel-to-sample name mapping ──────────────────────────\n")

meta$sample_clean <- gsub("[[:space:]]+", "_", meta$`Sample Name`)
meta$sample_clean <- gsub("[+]",          "",  meta$sample_clean)
meta$sample_clean <- gsub("_+",           "_", meta$sample_clean)
meta$sample_clean <- gsub("_$",           "",  meta$sample_clean)

tmt_map <- setNames(meta$sample_clean, meta$TMT)

cat("  TMT channel -> Sample name\n")
for (i in seq_along(tmt_map)) {
  cat(sprintf("    %-6s  ->  %s\n", names(tmt_map)[i], tmt_map[i]))
}
cat("\n")

## ── STEP 4: Extract abundance columns and rename ──────────────────────────────
cat("── STEP 4: Rename abundance columns ────────────────────────────────────\n")

known_codes <- c("126","127N","127C","128N","128C","129N","129C",
                 "130N","130C","131N","131C","132N","132C","133N",
                 "133C","134N","134C","135N")
tmt_pattern <- paste0("(", paste(known_codes, collapse = "|"), ")")

abund_idx  <- grep(tmt_pattern, names(prot_raw), perl = TRUE)
abund_cols <- names(prot_raw)[abund_idx]

extracted <- regmatches(abund_cols, regexpr(tmt_pattern, abund_cols, perl = TRUE))
new_names <- tmt_map[extracted]

cat("  BEFORE                                                              AFTER\n")
for (i in seq_along(abund_cols)) {
  cat(sprintf("  %-68s  ->  %s\n", abund_cols[i], new_names[i]))
}
cat("\n")

## ── STEP 5: Build data matrix (Accession as row names) ───────────────────────
cat("── STEP 5: Build data matrix ───────────────────────────────────────────\n")

abund_df           <- as.data.frame(prot_raw[, abund_idx])
names(abund_df)    <- new_names
rownames(abund_df) <- prot_raw$Accession

cat("  Matrix:", nrow(abund_df), "proteins x", ncol(abund_df), "samples\n\n")

## ── STEP 6: Convert zeros to NA ──────────────────────────────────────────────
cat("── STEP 6: Zero → NA conversion ───────────────────────────────────────\n")

abund_df[abund_df == 0] <- NA

cat("  NA counts per sample after zero conversion:\n")
na_counts <- colSums(is.na(abund_df))
for (nm in names(na_counts)) cat(sprintf("    %-50s : %d\n", nm, na_counts[nm]))
cat("\n")

## ── STEP 7: Median normalization per sample ───────────────────────────────────
cat("── STEP 7: Median normalization (sweep by column median) ───────────────\n")

col_medians <- apply(abund_df, 2, median, na.rm = TRUE)

cat("  Column medians BEFORE normalization:\n")
for (nm in names(col_medians)) cat(sprintf("    %-50s : %12.1f\n", nm, col_medians[nm]))

abund_norm <- sweep(abund_df, 2, col_medians, FUN = "/")

post_med <- apply(abund_norm, 2, median, na.rm = TRUE)
cat("\n  Column medians AFTER normalization (expected = 1.000000):\n")
for (nm in names(post_med)) cat(sprintf("    %-50s : %.6f\n", nm, post_med[nm]))
cat("\n")

## ── STEP 8: Report comparisons ────────────────────────────────────────────────
cat("── STEP 8: Pairwise comparisons ────────────────────────────────────────\n")

for (cmp in names(comparisons)) {
  cat(sprintf("  %s\n    A (numerator)  : %s\n    B (denominator): %s\n\n",
              cmp,
              paste(comparisons[[cmp]]$group_A, collapse = ", "),
              paste(comparisons[[cmp]]$group_B, collapse = ", ")))
}

## ── STEP 9: Per-comparison feature removal (>=60% missing) ───────────────────
cat("── STEP 9: Per-comparison feature removal ──────────────────────────────\n")
cat("  Rule: remove protein if NA in >= 60% of pooled samples per comparison\n\n")

filtered <- lapply(names(comparisons), function(cmp_name) {
  cmp     <- comparisons[[cmp_name]]
  cols    <- c(cmp$group_A, cmp$group_B)
  mat     <- abund_norm[, cols]
  n_total <- ncol(mat)
  cutoff  <- n_total * 0.6
  na_cnt  <- rowSums(is.na(mat))
  keep    <- na_cnt < cutoff
  cat(sprintf("  %-55s : %d -> %d proteins (removed %d, cutoff = %.1f NAs)\n",
              cmp_name, nrow(mat), sum(keep), sum(!keep), cutoff))
  mat[keep, ]
})
names(filtered) <- names(comparisons)
cat("\n")

## ── STEP 10: Compute global minimum and pseudocount ──────────────────────────
cat("── STEP 10: Global minimum and pseudocount ─────────────────────────────\n")

all_vals    <- unlist(lapply(filtered, function(m) m[!is.na(m)]))
global_min  <- min(all_vals, na.rm = TRUE)
pseudocount <- global_min / 2

cat(sprintf("  Global minimum (smallest non-missing value) : %.9f\n", global_min))
cat(sprintf("  Pseudocount (half of global minimum)        : %.9f\n\n", pseudocount))

## ── STEP 11: Impute remaining NAs with pseudocount ───────────────────────────
cat("── STEP 11: Imputation ─────────────────────────────────────────────────\n")

imputed <- lapply(names(filtered), function(cmp_name) {
  mat    <- filtered[[cmp_name]]
  na_cnt <- colSums(is.na(mat))

  cat(sprintf("  %s\n", cmp_name))
  cat("    NA counts before imputation:\n")
  for (nm in names(na_cnt)) cat(sprintf("      %-50s : %d\n", nm, na_cnt[nm]))

  mat[is.na(mat)] <- pseudocount

  post_med <- apply(mat, 2, median)
  cat("    Column medians after imputation:\n")
  for (nm in names(post_med)) cat(sprintf("      %-50s : %.7f\n", nm, post_med[nm]))
  cat("\n")
  mat
})
names(imputed) <- names(comparisons)

## ── STEP 12: Log2 transformation ─────────────────────────────────────────────
cat("── STEP 12: Log2 transformation ────────────────────────────────────────\n")

log2_list        <- lapply(imputed, log2)
names(log2_list) <- names(comparisons)
cat(sprintf("  Log2 applied to all %d comparison matrices.\n\n", length(log2_list)))

## ── STEP 13: PCA plots (one PDF per pairwise comparison) ─────────────────────
cat("── STEP 13: PCA plots ──────────────────────────────────────────────────\n")
cat("  Mode: pairwise (one PDF per comparison)\n")
cat("  Labels: ggrepel::geom_text_repel(), scale = FALSE\n\n")

pairwise_pca <- function(dataset, output_filename, cmp_name, group_colors,
                         pdf_width, pdf_height) {
  pca_data <- as.data.frame(t(dataset))

  # Strip _Replicate_N suffix to recover group label
  groups <- as.factor(sub("_Replicate_[0-9]+$", "", rownames(pca_data)))

  res.pca <- prcomp(pca_data, scale = FALSE)
  PC1     <- round(100 * summary(res.pca)$importance[2, 1], 2)
  PC2     <- round(100 * summary(res.pca)$importance[2, 2], 2)

  palette   <- group_colors[levels(groups)]
  color_map <- setNames(palette, levels(groups))

  cat(sprintf("  %s\n    Groups : %s\n    Colors : %s\n    PC1 = %.2f%%  PC2 = %.2f%%\n",
              cmp_name,
              paste(levels(groups), collapse = " | "),
              paste(palette, collapse = " | "),
              PC1, PC2))

  pca_coords       <- as.data.frame(res.pca$x[, 1:2])
  pca_coords$label <- rownames(pca_coords)
  pca_coords$group <- groups

  pdf(file = output_filename, width = pdf_width, height = pdf_height)
  pca_plot <- fviz_pca_ind(res.pca,
                           col.ind          = groups,
                           palette          = palette,
                           addEllipses      = FALSE,
                           ellipse.type     = "confidence",
                           legend.title     = "Groups",
                           repel            = FALSE,
                           label            = "none",
                           invisible        = "quali",
                           pointsize        = 3,
                           show.legend.text = FALSE) +
    ggrepel::geom_text_repel(
      data          = pca_coords,
      aes(x = PC1, y = PC2, label = label, color = group),
      size          = 3,
      box.padding   = 0.5,
      point.padding = 0.3,
      segment.size  = 0.3,
      segment.color = "grey50",
      max.overlaps  = Inf,
      show.legend   = FALSE
    ) +
    scale_color_manual(values = color_map) +
    labs(title = "",
         x = paste0("PC1 (", PC1, "%)"),
         y = paste0("PC2 (", PC2, "%)")) +
    theme_bw() +
    scale_shape_manual(values = rep(19, length(levels(groups))))
  print(pca_plot)
  dev.off()

  cat(sprintf("    Saved: %s\n\n", basename(output_filename)))
}

for (cmp_name in names(log2_list)) {
  out_pdf <- file.path(out_dir, paste0("PCA_", cmp_name, ".pdf"))
  pairwise_pca(log2_list[[cmp_name]], out_pdf, cmp_name, group_colors,
               pdf_width = 8, pdf_height = 5)
}

## ── STEP 14: Write CSV outputs ───────────────────────────────────────────────
cat("── STEP 14: Write CSV outputs ──────────────────────────────────────────\n")

annot_out <- file.path(out_dir, "Global_protein_annotations.csv")
write.csv(prot_annot, annot_out, row.names = FALSE, quote = FALSE)
cat(sprintf("  %-65s  (%d proteins x %d columns)\n",
            basename(annot_out), nrow(prot_annot), ncol(prot_annot)))

norm_out <- file.path(out_dir, "Global_normalized.csv")
write.csv(abund_norm, norm_out, quote = FALSE)
cat(sprintf("  %-65s  (%d proteins x %d samples)\n",
            basename(norm_out), nrow(abund_norm), ncol(abund_norm)))

for (cmp_name in names(log2_list)) {
  out_file <- file.path(out_dir, paste0("Global_", cmp_name, "_log2.csv"))
  write.csv(log2_list[[cmp_name]], out_file, quote = FALSE)
  cat(sprintf("  %-65s  (%d proteins x %d samples)\n",
              basename(out_file),
              nrow(log2_list[[cmp_name]]),
              ncol(log2_list[[cmp_name]])))
}
cat("\n")

## ── SUMMARY ──────────────────────────────────────────────────────────────────
cat("================================================================\n")
cat(" SUMMARY\n")
cat("================================================================\n")
cat(sprintf("  Input file      : %s\n", basename(file_path)))
cat(sprintf("  Proteins (raw)  : %d\n", nrow(prot_raw)))
cat(sprintf("  Samples         : %d\n", ncol(abund_norm)))
cat(sprintf("  Normalization   : median normalization per sample (sweep)\n"))
cat(sprintf("  Feature removal : per comparison, >= 60%% missing\n"))
cat(sprintf("  Pseudocount     : %.9f  (half of global min = %.9f)\n",
            pseudocount, global_min))
cat(sprintf("  Transformation  : log2\n\n"))

cat("  Proteins retained per comparison after feature removal:\n")
cat(sprintf("  %-55s  %8s  %8s  %8s\n", "Comparison", "Raw", "Retained", "Removed"))
cat(sprintf("  %s\n", strrep("-", 85)))
for (cmp_name in names(filtered)) {
  n_kept    <- nrow(filtered[[cmp_name]])
  n_removed <- nrow(prot_raw) - n_kept
  cat(sprintf("  %-55s  %8d  %8d  %8d\n", cmp_name, nrow(prot_raw), n_kept, n_removed))
}

cat("\n  Output files:\n")
cat(sprintf("    Global_protein_annotations.csv  (%d proteins x %d columns)\n",
            nrow(prot_annot), ncol(prot_annot)))
cat(sprintf("    Global_normalized.csv  (%d proteins x %d samples)\n",
            nrow(abund_norm), ncol(abund_norm)))
for (cmp_name in names(log2_list)) {
  cat(sprintf("    Global_%s_log2.csv\n", cmp_name))
}
for (cmp_name in names(log2_list)) {
  cat(sprintf("    PCA_%s.pdf\n", cmp_name))
}

## ── Write preprocessing summary table ────────────────────────────────────────
summary_df <- data.frame(
  Comparison        = names(filtered),
  Proteins_raw      = nrow(prot_raw),
  Proteins_retained = sapply(filtered, nrow),
  Proteins_removed  = nrow(prot_raw) - sapply(filtered, nrow),
  Pseudocount       = pseudocount,
  row.names         = NULL,
  stringsAsFactors  = FALSE
)
write.csv(summary_df,
          file.path(out_dir, "preprocess_global_summary.csv"),
          row.names = FALSE, quote = FALSE)
cat("Summary table written: preprocess_global_summary.csv\n")

cat("\n  Status: COMPLETED SUCCESSFULLY\n")
cat("================================================================\n")

sink()

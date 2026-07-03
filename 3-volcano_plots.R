## ============================================================
## TMT-MS Global Proteomics — Volcano Plots
## ============================================================
## Input : results_total_proteins.csv from diff_abundance.R
## Output: one PDF volcano plot per comparison
##         two CSVs per comparison (upregulated / downregulated
##         significant hits) — used as input by 4-heatmap.R
##
## Default thresholds (adjustable in USER CONFIGURATION):
##   p-value  : P.Value (unadjusted) < 0.05
##   FC cutoff: |log2FC| > log2(1.5)
##   x-axis   : auto-computed per comparison (ceiling of max |log2FC|)
##   labels   : top 10 hits per direction (by p-value)
##
## Run order: 1-preprocess_global.R -> 2-diff_abundance.R ->
##            3-volcano_plots.R -> 4-heatmap.R
## ============================================================

library(ggplot2)
library(ggrepel)
library(dplyr)

## ══════════════════════════════════════════════════════════════
##  USER CONFIGURATION — edit this section for each new project
## ══════════════════════════════════════════════════════════════

## Directory containing results_total_proteins.csv
## (output directory from 1-preprocess_global.R / 2-diff_abundance.R)
out_dir <- "/path/to/your/output_directory"

## ── Thresholds ────────────────────────────────────────────────
pval_cutoff    <- 0.05   # p-value threshold (unadjusted P.Value)
fc_threshold   <- 1.5    # fold-change threshold on linear scale (log2 applied internally)
n_labels       <- 10     # number of top hits to label per direction

## ── Comparisons ───────────────────────────────────────────────
## Must match the comparisons defined in 2-diff_abundance.R.
## Column names in results_total_proteins.csv are derived as:
##   logFC_<group2>_vs_<group1>
##   P.Value_<group2>_vs_<group1>
##
## group1 = reference (denominator)
## group2 = condition of interest (numerator)

comparisons <- list(
  list(
    group1 = "Control",
    group2 = "Treatment"
  )
)

## ══════════════════════════════════════════════════════════════
##  END OF USER CONFIGURATION
## ══════════════════════════════════════════════════════════════

cat("================================================================\n")
cat(" TMT Global Proteomics — Volcano Plots\n")
cat(" Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("================================================================\n\n")

## ── STEP 1: Load results ─────────────────────────────────────────────────────
cat("── STEP 1: Load results ────────────────────────────────────────────────\n")

total_report <- read.csv(file.path(out_dir, "results_total_proteins.csv"),
                         check.names = FALSE)
cat("  Results loaded:", nrow(total_report), "proteins x",
    ncol(total_report), "columns\n")
cat("  NA gene symbols (Gene_Symbol_New):",
    sum(is.na(total_report$Gene_Symbol_New)), "\n\n")

## ── STEP 2: Volcano plot function ────────────────────────────────────────────
cat("── STEP 2: Define vol_plot() ───────────────────────────────────────────\n")

vol_plot <- function(vol_df, group1, group2, lim1, lim2,
                     fc_threshold, pval_cutoff, n_labels,
                     log2fc_col, pval_col) {

  vol_df$log2fc <- vol_df[[log2fc_col]]
  vol_df$p_val  <- vol_df[[pval_col]]
  vol_df$new_label <- paste(vol_df$Gene_Symbol_New, vol_df$protein, sep = "_")

  pos <- vol_df %>%
    filter(p_val < pval_cutoff & log2fc >  log2(fc_threshold)) %>%
    arrange(p_val)
  neg <- vol_df %>%
    filter(p_val < pval_cutoff & log2fc < -log2(fc_threshold)) %>%
    arrange(p_val)

  cat(sprintf("  %s vs %s\n    Upregulated   (p < %.2f & log2FC >  %.3f): %d\n",
              group2, group1, pval_cutoff, log2(fc_threshold), nrow(pos)))
  cat(sprintf("    Downregulated (p < %.2f & log2FC < -%.3f): %d\n",
              pval_cutoff, log2(fc_threshold), nrow(neg)))

  # Write significant hits to CSV (used as input by heatmap.R)
  pos_file <- file.path(out_dir,
    paste0("TP_results_", group1, "_vs_", group2, "_pos_", fc_threshold, ".csv"))
  neg_file <- file.path(out_dir,
    paste0("TP_results_", group1, "_vs_", group2, "_neg_", fc_threshold, ".csv"))
  write.csv(pos, file = pos_file, row.names = FALSE)
  write.csv(neg, file = neg_file, row.names = FALSE)
  cat(sprintf("    Saved: %s\n", basename(pos_file)))
  cat(sprintf("    Saved: %s\n", basename(neg_file)))

  # Volcano plot
  pdf_file <- file.path(out_dir,
    paste0("volcano_plot_TP_", group1, "_vs_", group2, "_", fc_threshold, ".pdf"))

  pdf(file = pdf_file, height = 7, width = 7)
  volcano_plot <- ggplot(data = vol_df, aes(x = log2fc, y = -log10(p_val))) +

    geom_point(color = "light gray") +
    xlim(lim1, lim2) +

    geom_hline(yintercept = -log10(pval_cutoff), color = "black", linetype = "dashed") +
    annotate("text", x = lim1, y = -log10(pval_cutoff), hjust = 0, vjust = 1.3,
             label = paste0("P = ", pval_cutoff), size = 3) +
    geom_vline(xintercept = -log2(fc_threshold), color = "black", linetype = "dashed") +
    geom_vline(xintercept =  log2(fc_threshold), color = "black", linetype = "dashed") +

    geom_point(data = pos,
               aes(x = log2fc, y = -log10(p_val)), color = "#E64B35") +
    geom_text_repel(data = pos[seq_len(min(n_labels, nrow(pos))), ],
                    aes(x = log2fc, y = -log10(p_val), label = new_label),
                    max.overlaps = 100) +

    geom_point(data = neg,
               aes(x = log2fc, y = -log10(p_val)), color = "#4DBBD5") +
    geom_text_repel(data = neg[seq_len(min(n_labels, nrow(neg))), ],
                    aes(x = log2fc, y = -log10(p_val), label = new_label),
                    max.overlaps = 100) +

    labs(x = paste0("log2(FC)  (", group2, " vs. ", group1, ")"),
         y = "-log10(P-value)") +
    ggtitle("") +
    theme_bw()

  print(volcano_plot)
  dev.off()
  cat(sprintf("    Saved: %s\n\n", basename(pdf_file)))

  return(list(posDf = pos, negDf = neg))
}

cat("  Function defined.\n\n")

## ── STEP 3: Run volcano plots ────────────────────────────────────────────────
cat("── STEP 3: Generate volcano plots ──────────────────────────────────────\n")
cat(sprintf("  p-value type  : P.Value (unadjusted)\n"))
cat(sprintf("  p-value cutoff: %.2f\n", pval_cutoff))
cat(sprintf("  FC threshold  : %.2f  (log2 = %.4f)\n", fc_threshold, log2(fc_threshold)))
cat(sprintf("  Labels        : top %d hits per direction\n", n_labels))
cat(sprintf("  x-axis limits : auto-computed per comparison\n\n"))

all_vol_results <- lapply(comparisons, function(cmp) {
  log2fc_col <- paste0("logFC_",     cmp$group2, "_vs_", cmp$group1)
  pval_col   <- paste0("P.Value_",   cmp$group2, "_vs_", cmp$group1)

  log2fc_vals <- total_report[[log2fc_col]]
  max_abs <- ceiling(max(abs(log2fc_vals), na.rm = TRUE))
  lim1 <- -max_abs
  lim2 <-  max_abs
  cat(sprintf("  x-axis for %s vs %s: %d to %d\n", cmp$group2, cmp$group1, lim1, lim2))

  vol_plot(
    vol_df       = total_report,
    group1       = cmp$group1,
    group2       = cmp$group2,
    lim1         = lim1,
    lim2         = lim2,
    fc_threshold = fc_threshold,
    pval_cutoff  = pval_cutoff,
    n_labels     = n_labels,
    log2fc_col   = log2fc_col,
    pval_col     = pval_col
  )
})

## ── Summary ──────────────────────────────────────────────────────────────────
cat("================================================================\n")
cat(" SUMMARY\n")
cat("================================================================\n")
cat(sprintf("  %-45s  %6s  %6s\n", "Comparison (group2 vs group1)", "Up", "Down"))
cat(sprintf("  %s\n", strrep("-", 62)))
for (i in seq_along(comparisons)) {
  cmp   <- comparisons[[i]]
  label <- paste0(cmp$group2, " vs ", cmp$group1)
  cat(sprintf("  %-45s  %6d  %6d\n", label,
              nrow(all_vol_results[[i]]$posDf),
              nrow(all_vol_results[[i]]$negDf)))
}
cat(sprintf("\n  Thresholds: P.Value < %.2f | |log2FC| > log2(%.2f) = %.4f\n",
            pval_cutoff, fc_threshold, log2(fc_threshold)))
cat(sprintf("  Output per comparison: 1 PDF + 2 CSVs (pos / neg)\n"))
cat("================================================================\n")

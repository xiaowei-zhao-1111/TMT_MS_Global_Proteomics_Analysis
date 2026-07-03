## ============================================================
## TMT-MS Global Proteomics — Heatmaps
## ============================================================
## Input : pos/neg CSVs produced by 3-volcano_plots.R
## Output: two PDFs per comparison
##           (1) ordered heatmap (group1 | group2 columns)
##           (2) clustered heatmap (hierarchical clustering)
##
## Workflow per comparison:
##   1. Read upregulated / downregulated significant protein CSVs
##   2. Select top N proteins per direction by P.Value
##   3. Z-score scale across samples
##   4. Symmetrize color range around zero
##   5. Plot with pheatmap (RdBu palette)
##
## Run order: 1-preprocess_global.R -> 2-diff_abundance.R ->
##            3-volcano_plots.R -> 4-heatmap.R
## ============================================================

library(pheatmap)
library(RColorBrewer)
library(dplyr)
library(grid)
library(gtable)

## ══════════════════════════════════════════════════════════════
##  USER CONFIGURATION — edit this section for each new project
## ══════════════════════════════════════════════════════════════

## Directory containing the pos/neg CSV files from volcano_plots.R
out_dir <- "/path/to/your/output_directory"

## Top N proteins per direction (up + down) to display per heatmap
N <- 20

## PDF height in inches (increase if row labels overlap)
pdf_height <- 10

## FC threshold used in volcano_plots.R (must match, used to locate CSV files)
fc_threshold <- 1.5

## ── Comparisons ───────────────────────────────────────────────
## Must match the comparisons in volcano_plots.R and diff_abundance.R.
## group1 = reference  (left columns in ordered heatmap)
## group2 = condition  (right columns in ordered heatmap)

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
cat(" TMT Global Proteomics — Heatmaps\n")
cat(" Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("================================================================\n\n")

## ── Core heatmap function ─────────────────────────────────────────────────────
top_n_heatmap <- function(dataset, heatmap_name, pdf_height, cluster = FALSE) {

  # Z-score scale across samples
  heatmap_data_t    <- data.frame(t(dataset), check.names = FALSE, check.rows = FALSE)
  scaled_mat        <- scale(heatmap_data_t)
  scaled_mat[is.nan(scaled_mat)] <- 0  # zero-variance proteins -> z-score = 0
  heatmap_data_final <- data.frame(t(scaled_mat), check.names = FALSE, check.rows = FALSE)

  # Symmetrize color range around zero
  mx <- max(heatmap_data_final, na.rm = TRUE)
  mn <- min(heatmap_data_final, na.rm = TRUE)
  if (abs(mx) > abs(mn)) {
    heatmap_data_final[heatmap_data_final <= -abs(mn)] <- -abs(mx)
  } else {
    heatmap_data_final[heatmap_data_final >= mx] <- abs(mn)
  }

  plot_mat <- data.matrix(heatmap_data_final)
  plot_mat[is.na(plot_mat)] <- 0

  pdf(file = heatmap_name, height = pdf_height)
  heatmap_obj <- pheatmap(
    plot_mat,
    color           = colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100),
    border_color    = "grey70",
    cellwidth       = 20,
    cellheight      = 10,
    cluster_rows    = cluster,
    cluster_cols    = cluster,
    treeheight_row  = ifelse(cluster, 25, 0),
    treeheight_col  = ifelse(cluster, 25, 0),
    show_rownames   = TRUE,
    show_colnames   = TRUE,
    fontsize_row    = 8,
    fontsize_col    = 8,
    display_numbers = FALSE,
    silent          = TRUE
  )

  # Add "z-score" label aligned to row 8 of the color legend
  gt      <- heatmap_obj$gtable
  leg_idx <- which(gt$layout$name == "legend")
  mat_idx <- which(gt$layout$name == "matrix")

  if (length(leg_idx) > 0) {
    leg_l <- gt$layout$l[leg_idx]
    gt    <- gtable_add_cols(gt, unit(8, "mm"), pos = leg_l - 1)

    n_rows_mat <- nrow(plot_mat)
    y_npc      <- (n_rows_mat - 7.5) / n_rows_mat

    if (length(mat_idx) > 0) {
      mat_t <- gt$layout$t[mat_idx]
      mat_b <- gt$layout$b[mat_idx]
      gt <- gtable_add_grob(gt,
        textGrob("z-score", rot = 90, vjust = 0.5,
                 y = unit(y_npc, "npc"),
                 gp = gpar(fontsize = 8)),
        t = mat_t, b = mat_b, l = leg_l, r = leg_l,
        clip = "off", name = "legend_title"
      )
    } else {
      gt <- gtable_add_grob(gt,
        textGrob("z-score", rot = 90, vjust = 0.5,
                 y = unit(y_npc, "npc"),
                 gp = gpar(fontsize = 8)),
        t = 1, b = length(gt$heights), l = leg_l, r = leg_l,
        clip = "off", name = "legend_title"
      )
    }
  }
  grid.newpage()
  grid.draw(gt)
  dev.off()
}

## ── Generate heatmaps ────────────────────────────────────────────────────────
cat("── Generating heatmaps ─────────────────────────────────────────────────\n")
cat(sprintf("  p-value ranking : P.Value (ascending = most significant first)\n"))
cat(sprintf("  N top/bottom    : %d\n\n", N))

for (cmp in comparisons) {
  cat(sprintf("── %s vs %s\n", cmp$group2, cmp$group1))

  pval_col <- paste0("P.Value_", cmp$group2, "_vs_", cmp$group1)

  pos_file <- file.path(out_dir,
    paste0("TP_results_", cmp$group1, "_vs_", cmp$group2, "_pos_", fc_threshold, ".csv"))
  neg_file <- file.path(out_dir,
    paste0("TP_results_", cmp$group1, "_vs_", cmp$group2, "_neg_", fc_threshold, ".csv"))

  pos_df <- read.csv(pos_file, check.names = FALSE)
  neg_df <- read.csv(neg_file, check.names = FALSE)
  cat(sprintf("  Loaded: %d upregulated, %d downregulated significant proteins\n",
              nrow(pos_df), nrow(neg_df)))

  top_up   <- pos_df %>% slice_min(.data[[pval_col]], n = min(nrow(pos_df), N))
  top_down <- neg_df %>% slice_min(.data[[pval_col]], n = min(nrow(neg_df), N))
  cat(sprintf("  Using top %d up + top %d down\n", nrow(top_up), nrow(top_down)))

  # Upregulated rows first (top), downregulated rows second (bottom)
  heatmap_data <- data.frame(rbind(top_up, top_down),
                              check.rows = FALSE, check.names = FALSE)
  row.names(heatmap_data) <- make.unique(
    paste(heatmap_data$protein, heatmap_data$Gene_Symbol_New, sep = "_")
  )

  # Select sample columns: group1 first, group2 second
  grp1_cols <- colnames(heatmap_data)[grepl(paste0(cmp$group1, "_Replicate"),
                                            colnames(heatmap_data))]
  grp2_cols <- colnames(heatmap_data)[grepl(paste0(cmp$group2, "_Replicate"),
                                            colnames(heatmap_data))]
  heatmap_samples <- data.frame(
    heatmap_data[, c(grp1_cols, grp2_cols)],
    check.names = FALSE
  )
  cat(sprintf("  Sample columns: %d (%d group1, %d group2)\n",
              ncol(heatmap_samples), length(grp1_cols), length(grp2_cols)))

  if (nrow(heatmap_samples) == 0) {
    cat("  WARNING: No rows after filtering — skipping heatmap.\n\n")
    next
  }

  # Ordered heatmap (group1 | group2)
  heatmap_name <- file.path(out_dir,
    paste0("heatmap_", cmp$group2, "_vs_", cmp$group1, ".pdf"))
  top_n_heatmap(heatmap_samples, heatmap_name, pdf_height, cluster = FALSE)
  cat(sprintf("  Saved: %s\n", basename(heatmap_name)))

  # Clustered heatmap (hierarchical clustering on rows and columns)
  heatmap_name_clust <- file.path(out_dir,
    paste0("heatmap_", cmp$group2, "_vs_", cmp$group1, "_clustered.pdf"))
  top_n_heatmap(heatmap_samples, heatmap_name_clust, pdf_height, cluster = TRUE)
  cat(sprintf("  Saved: %s\n\n", basename(heatmap_name_clust)))
}

cat("================================================================\n")
cat(" SUMMARY\n")
cat("================================================================\n")
cat(sprintf("  Comparisons processed : %d\n", length(comparisons)))
cat(sprintf("  PDFs per comparison   : 2 (ordered + clustered)\n"))
cat(sprintf("  Settings: P.Value | top %d up + bottom %d down | RdBu palette\n", N, N))
cat("================================================================\n")

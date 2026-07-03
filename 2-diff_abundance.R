## ============================================================
## TMT-MS Global Proteomics — Differential Abundance Analysis
## ============================================================
## Method: paired limma — per-replicate differences are
## computed (group2 - group1), then an intercept-only limma
## model tests whether the mean difference is non-zero.
## This is equivalent to a moderated paired t-test.
##
## Pairing assumption: Replicate_N in group2 is paired with
## Replicate_N in group1. Keep replicate indices consistent
## across groups during sample preparation and in the
## "Sample Codes" sheet of your Proteome Discoverer export.
##
## Input : 1) Preprocessed data created by 1-preprocess_global.R
##         2) Original TMT-MS global proteomics Excel file (for protein annotations)
## Output: results_total_proteins.csv
##
## Run order: 1-preprocess_global.R -> 2-diff_abundance.R ->
##            3-volcano_plots.R -> 4-heatmap.R
## ============================================================

library(limma)
library(dplyr)
library(tidyr)
library(tibble)
library(readxl)
library(stringr)

## ══════════════════════════════════════════════════════════════
##  USER CONFIGURATION — edit this section for each new project
## ══════════════════════════════════════════════════════════════

## Directory containing the outputs from preprocess_global.R
out_dir <- "/path/to/your/output_directory"

## Path to the original TMT-MS global proteomics Excel file (needed to pull protein annotations)
file_path <- "/path/to/your/TMT_MS_global_proteomics_data.xlsx"

## ── Comparisons ───────────────────────────────────────────────
## Each entry must correspond to one comparison run in 1-preprocess_global.R.
##   name   : must match the list name used in 1-preprocess_global.R
##   group1 : reference group (denominator)
##   group2 : condition of interest (numerator)
##
## logFC = log2(group2) - log2(group1)
##
## Column names in the output are auto-derived as:
##   logFC_<group2>_vs_<group1>
##   P.Value_<group2>_vs_<group1>   etc.
##
## Use the same group names in 3-volcano_plots.R and 4-heatmap.R.

comparisons <- list(
  list(
    name   = "Treatment_vs_Control",
    group1 = "Control",
    group2 = "Treatment"
  )
)

## ── Group order for output columns ────────────────────────────
## Defines the left-to-right order of sample columns in the final results_total_proteins.csv.
## All replicates of each group are grouped together.

group_order <- c("Control", "Treatment")

## ══════════════════════════════════════════════════════════════
##  END OF USER CONFIGURATION
## ══════════════════════════════════════════════════════════════

cat("================================================================\n")
cat(" TMT Global Proteomics — Differential Abundance Analysis\n")
cat(" Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("================================================================\n\n")

## ── Limma helper functions ───────────────────────────────────────────────────

# Intercept-only limma on a pre-computed per-replicate difference matrix.
# Each column = one pair; each row = one protein.
limma_results_TP <- function(df, suffix) {
  delta_df_wide <- as.data.frame(df %>% pivot_wider(
    id_cols     = c(protein),
    names_from  = sample_id,
    values_from = "diff"
  ))
  rownames(delta_df_wide) <- delta_df_wide$protein
  delta_df_wide <- delta_df_wide[, -1]
  delta_matrix  <- as.matrix(delta_df_wide)

  cat(sprintf("    delta_matrix: %d proteins x %d pairs\n",
              nrow(delta_matrix), ncol(delta_matrix)))

  design <- matrix(1, ncol(delta_matrix), 1)
  colnames(design) <- "mu"

  fit     <- lmFit(delta_matrix, design)
  fit     <- eBayes(fit)
  results <- topTable(fit, coef = "mu", number = Inf, adjust.method = "BH")
  colnames(results) <- paste0(colnames(results), suffix)
  return(results)
}

# Subset to two groups, compute per-replicate log2 differences, call limma.
comp_totalP_res <- function(total_t, totalP_ls, group1, group2, suffix) {
  cat(sprintf("  %s (group2) vs %s (group1)\n", group2, group1))

  selectedTP <- total_t %>% filter(group_label %in% c(group1, group2))

  long_df <- selectedTP %>%
    pivot_longer(cols = all_of(totalP_ls), names_to = "protein", values_to = "value")

  comp_df <- long_df %>%
    pivot_wider(
      id_cols     = c(proteomics_type, sample_id, protein),
      names_from  = group_label,
      values_from = value
    )

  # Paired difference: log2(group2) - log2(group1) per replicate
  diff_df <- comp_df %>%
    mutate(diff = .data[[group2]] - .data[[group1]])

  limma_results_TP(diff_df, suffix)
}

## ── Run all comparisons ──────────────────────────────────────────────────────
all_results <- list()

for (i in seq_along(comparisons)) {
  cmp    <- comparisons[[i]]
  suffix <- paste0("_", cmp$group2, "_vs_", cmp$group1)

  cat(sprintf("── Comparison %d: %s%s\n", i, cmp$name,
              strrep("-", max(0, 55 - nchar(cmp$name)))))

  log2_mat <- read.csv(file.path(out_dir, paste0("Global_", cmp$name, "_log2.csv")),
                       row.names = 1, check.names = FALSE)
  cat(sprintf("  Loaded: %d proteins x %d samples\n", nrow(log2_mat), ncol(log2_mat)))

  total_t   <- as.data.frame(t(log2_mat))
  totalP_ls <- colnames(total_t)

  # Extract replicate label and group label from sample names
  total_t$sample_id       <- sub(".*_(Replicate_[0-9]+)$", "\\1", rownames(total_t))
  total_t$group_label     <- sub("_Replicate_[0-9]+$",      "",   rownames(total_t))
  total_t$proteomics_type <- "total"

  res <- comp_totalP_res(total_t, totalP_ls, cmp$group1, cmp$group2, suffix)

  adj_col <- paste0("adj.P.Val", suffix)
  lfc_col <- paste0("logFC",     suffix)
  cat(sprintf("  Proteins tested  : %d\n", nrow(res)))
  cat(sprintf("  adj.P.Val < 0.05 : %d  (up: %d  down: %d)\n",
              sum(res[[adj_col]] < 0.05, na.rm = TRUE),
              sum(res[[lfc_col]] > 0 & res[[adj_col]] < 0.05, na.rm = TRUE),
              sum(res[[lfc_col]] < 0 & res[[adj_col]] < 0.05, na.rm = TRUE)))
  cat(sprintf("  adj.P.Val < 0.01 : %d\n\n",
              sum(res[[adj_col]] < 0.01, na.rm = TRUE)))

  all_results[[i]] <- tibble::rownames_to_column(res, var = "protein")
}

## ── Join all comparison results by protein ───────────────────────────────────
cat("── Joining comparison results ──────────────────────────────────────────\n")

joined <- all_results[[1]]
for (i in seq_along(all_results)[-1]) {
  joined <- full_join(joined, all_results[[i]], by = "protein")
}
cat(sprintf("  Joined: %d proteins x %d columns\n\n", nrow(joined), ncol(joined)))

## ── Load protein annotations ─────────────────────────────────────────────────
cat("── Loading protein annotations from Proteome Discoverer Excel ──────────\n")

prot_raw <- read_excel(file_path, sheet = "Proteins")
cat(sprintf("  Loaded: %d proteins\n", nrow(prot_raw)))

# Derive Gene_Symbol_New: prefer "Gene Symbol" column; fall back to GN= in Description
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

## ── Combine log2 matrices from all comparisons ───────────────────────────────
cat("── Combining per-comparison log2 matrices ───────────────────────────────\n")

log2_list <- lapply(comparisons, function(cmp) {
  mat <- read.csv(file.path(out_dir, paste0("Global_", cmp$name, "_log2.csv")),
                  row.names = 1, check.names = FALSE)
  tibble::rownames_to_column(mat, var = "protein")
})

# Full-join all log2 matrices; coalesce duplicate columns (same sample appears in multiple comparisons with identical post-imputation values)
log2_combined <- log2_list[[1]]
for (i in seq_along(log2_list)[-1]) {
  log2_combined <- full_join(log2_combined, log2_list[[i]], by = "protein")
  dup_base <- unique(gsub("\\.x$|\\.y$", "",
                          grep("\\.x$|\\.y$", colnames(log2_combined), value = TRUE)))
  for (col in dup_base) {
    cx <- paste0(col, ".x"); cy <- paste0(col, ".y")
    log2_combined[[col]] <- coalesce(log2_combined[[cx]], log2_combined[[cy]])
    log2_combined[[cx]]  <- NULL
    log2_combined[[cy]]  <- NULL
  }
}

# Order sample columns: all replicates of each group together, per group_order
abund_cols <- unlist(lapply(group_order, function(g) {
  sort(grep(paste0("^", g, "_Replicate_"), colnames(log2_combined), value = TRUE))
}))

missing_cols <- setdiff(abund_cols, colnames(log2_combined))
if (length(missing_cols) > 0)
  warning("Missing sample columns: ", paste(missing_cols, collapse = ", "))

cat(sprintf("  Log2 combined: %d proteins x %d sample columns\n\n",
            nrow(log2_combined), length(abund_cols)))

## ── Merge results, annotations, and log2 abundances ──────────────────────────
cat("── Merging limma results, annotations, and log2 abundances ─────────────\n")

total_report <- merge(joined, prot_annot, by.x = "protein", by.y = "Accession", all = TRUE)
total_report <- merge(total_report,
                      log2_combined[, c("protein", abund_cols)],
                      by = "protein", all = TRUE)
cat(sprintf("  Merged report: %d proteins x %d columns\n\n",
            nrow(total_report), ncol(total_report)))

## ── Select and order final columns ───────────────────────────────────────────
annot_cols <- c("Gene_Symbol", "Gene_Symbol_New", "Description",
                "Coverage [%]", "# Peptides", "# Unique Peptides", "MW [kDa]")
stat_cols  <- unlist(lapply(comparisons, function(cmp) {
  sfx <- paste0("_", cmp$group2, "_vs_", cmp$group1)
  paste0(c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"), sfx)
}))

total_report <- total_report[, c("protein", annot_cols, abund_cols, stat_cols)]

## ── Write output ─────────────────────────────────────────────────────────────
out_file <- file.path(out_dir, "results_total_proteins.csv")
write.csv(total_report, file = out_file, row.names = FALSE)
cat(sprintf("── Output written: %s\n", basename(out_file)))
cat(sprintf("   Rows: %d | Columns: %d\n\n", nrow(total_report), ncol(total_report)))

## ── Summary ──────────────────────────────────────────────────────────────────
cat("================================================================\n")
cat(" SUMMARY\n")
cat("================================================================\n")
cat(sprintf("  %-50s  %8s  %8s  %5s  %5s\n",
            "Comparison", "Tested", "Sig<0.05", "Up", "Down"))
cat(sprintf("  %s\n", strrep("-", 80)))

for (i in seq_along(comparisons)) {
  cmp     <- comparisons[[i]]
  sfx     <- paste0("_", cmp$group2, "_vs_", cmp$group1)
  adj_col <- paste0("adj.P.Val", sfx)
  lfc_col <- paste0("logFC",     sfx)
  n_test  <- sum(!is.na(total_report[[adj_col]]))
  n_sig   <- sum(total_report[[adj_col]] < 0.05, na.rm = TRUE)
  n_up    <- sum(total_report[[lfc_col]] > 0 & total_report[[adj_col]] < 0.05, na.rm = TRUE)
  n_dn    <- sum(total_report[[lfc_col]] < 0 & total_report[[adj_col]] < 0.05, na.rm = TRUE)
  cat(sprintf("  %-50s  %8d  %8d  %5d  %5d\n", cmp$name, n_test, n_sig, n_up, n_dn))
}

cat(sprintf("\n  Total proteins in output : %d\n", nrow(total_report)))
cat(sprintf("  Total columns in output  : %d\n", ncol(total_report)))
cat(sprintf("  Output file              : %s\n", basename(out_file)))
cat("================================================================\n")

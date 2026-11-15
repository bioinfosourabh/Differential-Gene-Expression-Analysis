#!/usr/bin/env Rscript
# =============================================================================
# differential_expression_analysis.R
#
# DESeq2 differential expression for a two-group design with apeglm
# log2 fold-change shrinkage.
#
# Usage (from the repository root):
#   Rscript Scripts/differential_expression_analysis.R \
#       [counts.csv] [sample_info.txt] [output_dir] [reference_level]
# Defaults: Data/counts.csv  Data/sample_info.txt  results  Control
#
# Inputs
#   counts.csv       raw integer counts; first column gene ID, one column per sample
#   sample_info.txt  tab-separated; columns 'sample' and 'condition'; optional
#                    column 'replicate' naming technical-replicate groups, which
#                    are summed with DESeq2::collapseReplicates() before testing
# =============================================================================

set.seed(42)

# Load required libraries (install with: Rscript install_packages.R)
packages <- c("DESeq2", "apeglm", "ggplot2", "ggrepel", "pheatmap")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Missing packages: ", paste(missing, collapse = ", "),
       ". Run 'Rscript install_packages.R' first.")
}
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
})

args <- commandArgs(trailingOnly = TRUE)
counts_file <- if (length(args) >= 1) args[1] else "Data/counts.csv"
sample_file <- if (length(args) >= 2) args[2] else "Data/sample_info.txt"
out_dir     <- if (length(args) >= 3) args[3] else "results"
ref_level   <- if (length(args) >= 4) args[4] else "Control"

alpha <- 0.05        # FDR threshold
lfc_cutoff <- 1      # |log2FC| threshold for the significant-gene table
min_count <- 10      # pre-filter: >= min_count reads ...

fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))

# ---- Load count data and sample metadata ---------------------------------------
count_data <- read.csv(counts_file, header = TRUE, check.names = FALSE,
                       stringsAsFactors = FALSE)
sample_info <- read.table(sample_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Validate the count table: every row needs a gene ID and integer counts.
gene_ids <- as.character(count_data[[1]])
count_data <- as.matrix(count_data[, -1, drop = FALSE])
if (any(is.na(gene_ids) | gene_ids == "")) stop("Rows without a gene ID in ", counts_file)
if (anyNA(count_data)) stop("Missing values in ", counts_file)
if (any(count_data < 0) || any(count_data != round(count_data))) {
  stop("Counts must be non-negative integers (raw counts).")
}
storage.mode(count_data) <- "integer"

# Genes listed more than once (e.g. tRNA genes sharing a symbol) are summed.
if (anyDuplicated(gene_ids)) {
  msg("Summing rows of duplicated gene IDs: ",
      paste(unique(gene_ids[duplicated(gene_ids)]), collapse = ", "))
}
count_data <- rowsum(count_data, group = gene_ids, reorder = FALSE)
msg("Count matrix: ", nrow(count_data), " genes x ", ncol(count_data), " samples")

# Match samples by name rather than by position.
stopifnot(all(c("sample", "condition") %in% colnames(sample_info)))
if (!setequal(colnames(count_data), sample_info$sample)) {
  stop("Sample names differ between ", counts_file, " and ", sample_file)
}
rownames(sample_info) <- sample_info$sample
sample_info <- sample_info[colnames(count_data), , drop = FALSE]
sample_info$condition <- relevel(factor(sample_info$condition), ref = ref_level)
if (nlevels(sample_info$condition) != 2) stop("Exactly two conditions are expected.")
trt_level <- setdiff(levels(sample_info$condition), ref_level)
print(table(sample_info$condition))

# ---- Check for technical replicates -------------------------------------------------
# Pairs of libraries that are far more similar to each other than to any other
# sample usually indicate technical replicates (re-sequencing of one library).
# They are reported here; supply a 'replicate' column in sample_info to sum them.
logcpm <- log2(t(t(count_data) / colSums(count_data)) * 1e6 + 1)
logcpm <- logcpm[rowMeans(count_data) >= 20, , drop = FALSE]
cor_mat <- cor(logcpm)
diag(cor_mat) <- NA
nearest <- apply(cor_mat, 1, which.max)
replicate_check <- data.frame(
  sample = colnames(cor_mat),
  nearest_sample = colnames(cor_mat)[nearest],
  r_nearest = apply(cor_mat, 1, max, na.rm = TRUE),
  r_next = apply(cor_mat, 1, function(x) sort(x, decreasing = TRUE)[2]),
  mutual_pair = nearest[nearest] == seq_along(nearest)
)
write.csv(replicate_check, file.path(out_dir, "replicate_check.csv"), row.names = FALSE)
n_pairs <- sum(replicate_check$mutual_pair &
                 replicate_check$r_nearest - replicate_check$r_next > 0.01) / 2
if (n_pairs > 0 && !"replicate" %in% colnames(sample_info)) {
  warning(sprintf(paste0("%g mutually nearest sample pairs are clearly more similar to each other ",
                         "than to any other sample (see replicate_check.csv). If these are ",
                         "technical replicates, add a 'replicate' column to the sample table."),
                  n_pairs), call. = FALSE)
}

# ---- Create DESeq2 dataset ---------------------------------------------------------
dds <- DESeqDataSetFromMatrix(countData = count_data,
                              colData = sample_info,
                              design = ~ condition)

if ("replicate" %in% colnames(sample_info)) {
  dds <- collapseReplicates(dds, groupby = dds$replicate, run = dds$sample)
  msg("Technical replicates summed: ", ncol(dds), " biological samples")
}

# ---- Pre-filter lowly expressed genes ------------------------------------------------
# Keep genes with >= 10 reads in at least as many samples as the smallest group,
# so that a gene expressed in only one group can be retained.
min_samples <- min(table(dds$condition))
keep_genes <- rowSums(counts(dds) >= min_count) >= min_samples
dds <- dds[keep_genes, ]
msg(sprintf("Pre-filter (>= %d reads in >= %d samples): %d of %d genes kept",
            min_count, min_samples, sum(keep_genes), length(keep_genes)))

# ---- Run DESeq2 analysis ---------------------------------------------------------------
dds <- DESeq(dds)
coef_name <- paste0("condition_", trt_level, "_vs_", ref_level)
stopifnot(coef_name %in% resultsNames(dds))

# Export normalized counts
normalized_counts <- counts(dds, normalized = TRUE)
write.csv(normalized_counts, file.path(out_dir, "normalized_counts.csv"))

# ---- Extract results: Wald test + apeglm shrinkage -----------------------------
results_dds <- results(dds, name = coef_name, alpha = alpha)
summary(results_dds)
results_shrunk <- lfcShrink(dds, coef = coef_name, type = "apeglm", res = results_dds)

de_table <- data.frame(
  Gene = rownames(results_dds),
  baseMean = results_dds$baseMean,
  log2FoldChange = results_shrunk$log2FoldChange,      # apeglm-shrunken
  lfcSE = results_shrunk$lfcSE,
  log2FoldChange_MLE = results_dds$log2FoldChange,     # unshrunken
  stat = results_dds$stat,
  pvalue = results_dds$pvalue,
  padj = results_dds$padj
)
de_table <- de_table[order(de_table$padj, de_table$pvalue, na.last = TRUE), ]
significant_results <- subset(de_table, !is.na(padj) & padj < alpha &
                                abs(log2FoldChange) > lfc_cutoff)

write.csv(de_table, file.path(out_dir, "DE_results_all.csv"), row.names = FALSE)
write.csv(significant_results, file.path(out_dir, "DE_results_significant.csv"), row.names = FALSE)
msg(sprintf("Genes tested: %d; padj < %.2f: %d; padj < %.2f and |shrunken log2FC| > %g: %d (%d up, %d down in %s)",
            nrow(de_table), alpha, sum(de_table$padj < alpha, na.rm = TRUE), alpha, lfc_cutoff,
            nrow(significant_results), sum(significant_results$log2FoldChange > 0),
            sum(significant_results$log2FoldChange < 0), trt_level))

# ---- Transform data for visualization ---------------------------------------------
# rlog is suitable for this sample size; blind = FALSE uses the design-informed
# dispersion trend. Use vst() instead for much larger studies.
rlog_transformed <- rlog(dds, blind = FALSE)
write.csv(assay(rlog_transformed), file = file.path(out_dir, "rlog_transformed_counts.csv"),
          quote = FALSE, row.names = TRUE)

# ---- Merge results with normalized counts ------------------------------------------
final_data <- merge(de_table, data.frame(Gene = rownames(normalized_counts), normalized_counts,
                                         check.names = FALSE),
                    by = "Gene", sort = FALSE)
final_data <- final_data[order(final_data$padj, na.last = TRUE), ]
write.csv(final_data, file = file.path(out_dir, "final_results.csv"), quote = FALSE, row.names = FALSE)

# ---- Figures ---------------------------------------------------------------------
cond_cols <- setNames(c("#1E5AA8", "#C41E3A"), c(ref_level, trt_level))

# MA plot (shrunken log2 fold changes)
png(file.path(fig_dir, "MA_plot.png"), width = 7, height = 5.5, units = "in", res = 300)
plotMA(results_shrunk, alpha = alpha, ylim = c(-5, 5),
       main = sprintf("MA plot: %s vs %s (apeglm)", trt_level, ref_level))
abline(h = c(-lfc_cutoff, lfc_cutoff), lty = 2, col = "grey40")
invisible(dev.off())

# Volcano plot
vol <- de_table[!is.na(de_table$padj), ]
vol$class <- "Not significant"
vol$class[vol$padj < alpha & vol$log2FoldChange > lfc_cutoff] <- paste("Higher in", trt_level)
vol$class[vol$padj < alpha & vol$log2FoldChange < -lfc_cutoff] <- paste("Lower in", trt_level)
vol$class <- factor(vol$class, levels = c(paste("Higher in", trt_level),
                                          paste("Lower in", trt_level), "Not significant"))
labs_df <- head(vol[vol$class != "Not significant", ], 20)
p_vol <- ggplot(vol, aes(log2FoldChange, -log10(padj), colour = class)) +
  geom_point(size = 1, alpha = 0.6) +
  geom_hline(yintercept = -log10(alpha), linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", colour = "grey40") +
  geom_text_repel(data = labs_df, aes(label = Gene), size = 3, show.legend = FALSE,
                  max.overlaps = 30) +
  scale_colour_manual(values = setNames(c("#C41E3A", "#1E5AA8", "grey75"), levels(vol$class)),
                      name = NULL, drop = FALSE) +
  labs(title = sprintf("%s vs %s", trt_level, ref_level),
       subtitle = sprintf("padj < %.2f and |log2FC| > %g (apeglm-shrunken)", alpha, lfc_cutoff),
       x = "log2 fold change", y = "-log10 adjusted p-value") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "volcano_plot.png"), p_vol, width = 8, height = 7, dpi = 300)

# PCA of rlog-transformed counts (500 most variable genes)
pca_data <- plotPCA(rlog_transformed, intgroup = "condition", returnData = TRUE, ntop = 500)
pct <- round(100 * attr(pca_data, "percentVar"), 1)
p_pca <- ggplot(pca_data, aes(PC1, PC2, colour = condition)) +
  geom_point(size = 3) +
  scale_colour_manual(values = cond_cols) +
  labs(title = "PCA (rlog, 500 most variable genes)",
       x = sprintf("PC1 (%.1f%%)", pct[1]), y = sprintf("PC2 (%.1f%%)", pct[2])) +
  theme_bw(base_size = 12)
ggsave(file.path(fig_dir, "PCA_plot.png"), p_pca, width = 7, height = 5.5, dpi = 300)

# Heatmap of the top 50 significant genes (row z-scores of rlog values)
top_genes <- head(significant_results$Gene, 50)
if (length(top_genes) >= 2) {
  ann <- data.frame(condition = colData(rlog_transformed)$condition,
                    row.names = colnames(rlog_transformed))
  pheatmap(assay(rlog_transformed)[top_genes, ], scale = "row",
           color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
           breaks = seq(-3, 3, length.out = 101),
           annotation_col = ann, annotation_colors = list(condition = cond_cols),
           show_colnames = FALSE, fontsize_row = 7, border_color = NA,
           main = sprintf("Top %d DE genes (row z-score, rlog)", length(top_genes)),
           filename = file.path(fig_dir, "heatmap_top_DE_genes.png"), width = 8, height = 10)
} else {
  msg("Fewer than two significant genes; heatmap skipped.")
}

# Sample-to-sample correlation (used to inspect replicate structure)
pheatmap(cor(assay(rlog_transformed)),
         annotation_col = data.frame(condition = colData(rlog_transformed)$condition,
                                     row.names = colnames(rlog_transformed)),
         annotation_colors = list(condition = cond_cols), border_color = NA,
         main = "Sample-to-sample Pearson correlation (rlog)",
         filename = file.path(fig_dir, "sample_correlation_heatmap.png"), width = 9, height = 8)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
msg("Results written to ", normalizePath(out_dir))

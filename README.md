# Differential gene expression analysis with DESeq2

[![deseq2-example](https://github.com/bioinfosourabh/differential-gene-expression-analysis/actions/workflows/deseq2-example.yml/badge.svg)](https://github.com/bioinfosourabh/differential-gene-expression-analysis/actions/workflows/deseq2-example.yml)

A short R workflow for two-group differential expression analysis of bulk RNA-seq counts with DESeq2. It applies apeglm log2 fold-change shrinkage, writes result tables and diagnostic figures, and comes with an example dataset and a single script.

For a larger worked example (QC, xCell and pathway enrichment on a breast cancer cohort), see [bulk-rna-seq](https://github.com/bioinfosourabh/bulk-rna-seq).

## Contents

```
Data/counts.csv                              raw gene-level counts (genes x samples)
Data/sample_info.txt                         sample table (sample, condition)
Scripts/differential_expression_analysis.R   the workflow
install_packages.R                           installs DESeq2, apeglm, ggplot2, ggrepel, pheatmap
.github/workflows/deseq2-example.yml         runs the workflow on the example data (GitHub Actions)
```

## Example data

Raw counts for 37,686 genes (NCBI gene symbols) in 28 GEO samples (GSM7373348 to GSM7373375), labelled `Control` (n = 8) and `Sepsis` (n = 20) in `sample_info.txt`.

An earlier version of `counts.csv` had 61,020 rows. The last 23,334 rows (file lines 37,688-61,021) had no gene identifier and only 12 of 28 values, so they could not be assigned to genes. They have been removed. One symbol (TRNAV-CAC) occurs twice; the script sums such rows.

Two features of these data affect interpretation (see [Notes on the example data](#notes-on-the-example-data)):

- the 28 libraries form 14 pairs of near-identical profiles;
- sex is completely confounded with condition.

## Requirements

R (>= 4.3) with DESeq2 and apeglm (Bioconductor) and ggplot2, ggrepel and pheatmap (CRAN):

```sh
Rscript install_packages.R
```

## Usage

From the repository root:

```sh
Rscript Scripts/differential_expression_analysis.R
```

This uses `Data/counts.csv` and `Data/sample_info.txt` and writes to `results/`. Other inputs, an output directory and the reference level can be given as positional arguments:

```sh
Rscript Scripts/differential_expression_analysis.R counts.csv sample_info.txt out_dir Control
```

Input format:

- **`counts.csv`:** raw integer counts, gene IDs in the first column, one column per sample.
- **`sample_info.txt`:** tab-separated, with columns `sample` and `condition`. Samples are matched to count columns by name, so the order does not matter. An optional `replicate` column groups technical replicates, which are summed with `DESeq2::collapseReplicates()` before testing.

Running on the example data takes under a minute.

## Workflow

1. **Load and validate.** The script stops on rows without a gene ID, missing values, non-integer or negative counts, or sample names that differ between the two files. Duplicated gene IDs are summed.
2. **Replicate check.** For every sample, the Pearson correlation of log-CPM values with its most similar sample is compared with the next most similar. Mutually nearest pairs that stand out are reported in `replicate_check.csv` and in a warning.
3. **Pre-filter.** Genes are kept if they have at least 10 reads in at least as many samples as the smallest group (8 here). A gene expressed in only one group can therefore pass, while genes with sporadic counts are removed.
4. **Model.** A `DESeqDataSet` is built with design `~ condition` and `Control` as reference, and `DESeq()` is run (size factors, dispersion estimation, negative binomial GLM, Wald test).
5. **Results.** `results(dds, name = "condition_Sepsis_vs_Control", alpha = 0.05)` gives Benjamini-Hochberg adjusted p-values with independent filtering. Log2 fold changes are then shrunk with apeglm: `lfcShrink(type = "apeglm")`. Positive values mean higher expression in Sepsis.
6. **Transform.** A regularised log transformation (`rlog`, `blind = FALSE`) is applied for visualisation.
7. **Figures.** MA plot, volcano plot, PCA, heatmap of the top 50 significant genes, and a sample correlation heatmap.

```r
dds <- DESeqDataSetFromMatrix(countData = count_data, colData = sample_info, design = ~ condition)
keep_genes <- rowSums(counts(dds) >= 10) >= min(table(dds$condition))
dds <- DESeq(dds[keep_genes, ])
results_dds <- results(dds, name = "condition_Sepsis_vs_Control", alpha = 0.05)
results_shrunk <- lfcShrink(dds, coef = "condition_Sepsis_vs_Control", type = "apeglm", res = results_dds)
```

## Output

| File | Description |
|---|---|
| `DE_results_all.csv` | All tested genes, sorted by adjusted p-value: baseMean, apeglm-shrunken `log2FoldChange` and its `lfcSE`, unshrunken `log2FoldChange_MLE`, Wald `stat`, `pvalue`, `padj` |
| `DE_results_significant.csv` | Genes with padj < 0.05 and \|shrunken log2FC\| > 1 |
| `normalized_counts.csv` | Size-factor-normalised counts |
| `rlog_transformed_counts.csv` | rlog values used for the PCA and heatmaps |
| `final_results.csv` | `DE_results_all.csv` merged with normalised counts per gene |
| `replicate_check.csv` | Nearest-sample correlations used to detect technical replicates |
| `figures/MA_plot.png` | Shrunken log2FC against mean normalised count |
| `figures/volcano_plot.png` | Shrunken log2FC against -log10 padj, top 20 significant genes labelled |
| `figures/PCA_plot.png` | PCA of rlog values (500 most variable genes) |
| `figures/heatmap_top_DE_genes.png` | Row z-scores of the 50 most significant genes |
| `figures/sample_correlation_heatmap.png` | Pearson correlation between samples |
| `sessionInfo.txt` | R and package versions |

On the example data, 14,452 genes pass the filter. Of these, 9,108 have padj < 0.05, and 4,172 also have |shrunken log2FC| > 1 (2,035 higher and 2,137 lower in Sepsis).

## Notes on the example data

**Paired libraries.** The 28 samples form 14 consecutive pairs (GSM7373348/49, GSM7373350/51, ...). Within each pair the Pearson correlation of log-CPM values is 0.996-0.998, compared with at most 0.976 to any other sample, and the pairs overlap in the PCA. This pattern is typical of technical replicates (the same library sequenced twice). If that is the case, the effective design is 4 Control vs 10 Sepsis individuals, and treating the 28 libraries as independent overstates the evidence. The GEO sample descriptions should be checked. If the pairs are confirmed as technical replicates, add a `replicate` column to `sample_info.txt` (the same label for both members of a pair) and the script will sum them before testing. With that change, 3,768 genes have padj < 0.05 and |shrunken log2FC| > 1.

**Sex confounding.** All 8 Control samples express XIST and no Y-chromosome genes, and all 20 Sepsis samples express Y-chromosome genes (RPS4Y1, DDX3Y, KDM5D, UTY, EIF1AY) and not XIST. Sex is therefore completely confounded with condition and cannot be included as a covariate. The most significant genes in the results are sex-chromosome genes for this reason, and differences in sex-biased autosomal expression cannot be separated from the effect of sepsis in this dataset.

## License

MIT; see [LICENSE](LICENSE).

## Author

Sourabh Kumar · [bioinfosourabh@gmail.com](mailto:bioinfosourabh@gmail.com) · [bioinfosourabh.netlify.app](https://bioinfosourabh.netlify.app) · ORCID [0009-0009-5840-9830](https://orcid.org/0009-0009-5840-9830)

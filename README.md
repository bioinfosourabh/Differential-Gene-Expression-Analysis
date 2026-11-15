# Differential Gene Expression Analysis with DESeq2

A short, reproducible R workflow for differential gene expression analysis of bulk RNA-seq count data with DESeq2, with an example dataset and a single script.

For a larger worked example (DESeq2 with apeglm shrinkage, QC, xCell deconvolution and pathway enrichment on a breast cancer cohort), see [Bulk-RNA-Seq](https://github.com/bioinfosourabh/Bulk-RNA-Seq).

## Contents

```
Data/counts.csv                                  raw gene-level counts (genes x samples)
Data/sample_info.txt                             sample metadata (sample, condition)
Scripts/Differential_gene_expression_analysis    R script for the full workflow
```

The example data are raw counts for 61,020 genes in 28 GEO samples (GSM7373348 to GSM7373375), labelled `Control` (n = 8) and `Sepsis` (n = 20) in `sample_info.txt`.

## Requirements

R with the Bioconductor packages `DESeq2` and `apeglm`. The script installs them with BiocManager if they are missing:

```r
packages <- c("DESeq2", "apeglm")
if (!all(packages %in% installed.packages())) {
    install.packages("BiocManager", dependencies = TRUE)
    BiocManager::install(packages)
}
```

## Input

- `counts.csv`: raw integer counts, genes in rows, samples in columns, gene IDs in the first column.
- `sample_info.txt`: tab-separated, with a header and one row per sample in the same order as the count columns; must contain a `condition` column.

## Usage

The script reads `counts.csv` and `sample_info.txt` from the working directory and writes its outputs there. To run it on the example data:

```sh
cd Data
Rscript ../Scripts/Differential_gene_expression_analysis
```

## Workflow

1. **Load data:** read the count matrix and sample metadata.
2. **Pre-filter:** genes with a zero count in any sample are removed (zeros are set to `NA` and incomplete rows dropped), then genes with fewer than 10 total counts are removed. Note that the first filter is strict and removes genes that are unexpressed in only one sample.
3. **Model:** build a `DESeqDataSet` with design `~ condition` and run `DESeq()`.
4. **Results:** `results(dds, alpha = 0.05)`, ordered by adjusted p-value. The comparison is the last level of `condition` against the first (alphabetical by default, here `Sepsis` vs `Control`).
5. **Transform:** regularised log transformation (`rlog`) for visualisation.
6. **Combine:** merge the DE results with normalised counts into one table.

```r
dds <- DESeqDataSetFromMatrix(countData = filtered_counts,
                              colData = sample_info,
                              design = ~ condition)
keep_genes <- rowSums(counts(dds)) >= 10
dds <- dds[keep_genes, ]
dds <- DESeq(dds)
results_dds <- results(dds, alpha = 0.05)
```

## Output

| File | Description |
|---|---|
| `normalized_counts.csv` | DESeq2 size-factor-normalised counts |
| `DEG_results.csv` | DESeq2 results for all tested genes, sorted by adjusted p-value (filter on `padj < 0.05` for significant genes) |
| `rlog_transformed_counts.csv` | rlog-transformed expression values for visualisation |
| `final_results.csv` | DE results merged with normalised counts per gene |

`apeglm` is installed and loaded but log-fold-change shrinkage is not applied in this script; `lfcShrink(dds, coef = 2, type = "apeglm")` can be added if shrunken fold changes are needed.

## License

MIT, see [LICENSE](LICENSE).

## Author

Sourabh Kumar · [bioinfosourabh@gmail.com](mailto:bioinfosourabh@gmail.com) · [bioinfosourabh.netlify.app](https://bioinfosourabh.netlify.app) · ORCID [0009-0009-5840-9830](https://orcid.org/0009-0009-5840-9830)

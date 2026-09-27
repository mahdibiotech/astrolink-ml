#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
})

input_rds <-
    "data/processed/GSE186003/astrolink_subset_v3_ucell.rds"

output_file <-
    "results/tables/GSE186003/gene_matching_universe.tsv"

obj <- readRDS(input_rds)

DefaultAssay(obj) <- "RNA"

counts <- LayerData(
    obj,
    assay = "RNA",
    layer = "counts"
)

data <- LayerData(
    obj,
    assay = "RNA",
    layer = "data"
)

if (!identical(rownames(counts), rownames(data))) {
    stop("counts/data gene ordering differs.")
}

if (!identical(colnames(counts), colnames(data))) {
    stop("counts/data cell ordering differs.")
}

# Detection from raw counts
n_detected <- Matrix::rowSums(counts > 0)

detection_pct <-
    100 * n_detected / ncol(counts)

# Mean normalized expression
mean_expression <-
    Matrix::rowMeans(data)

result <- data.frame(
    gene = rownames(counts),
    n_detected_cells = as.integer(n_detected),
    detection_pct = as.numeric(detection_pct),
    mean_expression = as.numeric(mean_expression),
    stringsAsFactors = FALSE
)

dir.create(
    dirname(output_file),
    recursive = TRUE,
    showWarnings = FALSE
)

write.table(
    result,
    output_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

mechanistic <- c(
    "Slc1a2",
    "Slc1a3",
    "Glul",
    "Gls",
    "Slc16a1",
    "Slc16a3",
    "Slc16a7",
    "Ldha",
    "Ldhb",
    "Slc2a1",
    "Slc2a3"
)

cat("\n========================================\n")
cat("MATCHING UNIVERSE\n")
cat("========================================\n")

cat("Genes:", nrow(result), "\n")
cat(
    "Detected genes:",
    sum(result$n_detected_cells > 0),
    "\n"
)

cat("\nMechanistic targets:\n\n")

print(
    result[
        match(mechanistic, result$gene),
    ],
    row.names = FALSE,
    digits = 5
)

cat("\nSaved:", output_file, "\n")

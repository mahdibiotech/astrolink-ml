#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
})

input_rds <-
    "data/processed/GSE154208/gse154208_filtered.rds"

output_rds <-
    "data/processed/GSE154208/gse154208_normalized_full.rds"

obj <- readRDS(input_rds)

DefaultAssay(obj) <- "RNA"

cat("\nCells:", ncol(obj), "\n")
cat("Genes:", nrow(obj), "\n")

cat("\nLayers before:\n")
print(Layers(obj[["RNA"]]))

# No ScaleData, PCA or UMAP.
# We only create the sparse log-normalized RNA data layer.
obj <- NormalizeData(
    obj,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
)

cat("\nLayers after normalization:\n")
print(Layers(obj[["RNA"]]))

gc()

saveRDS(
    obj,
    output_rds,
    compress = TRUE
)

cat("\nSaved:", output_rds, "\n")
cat("Cells:", ncol(obj), "\n")
cat("Done.\n")

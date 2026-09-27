#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
})

input_rds <-
    "data/processed/GSE186003/astrolink_subset_v3_ucell.rds"

output_file <-
    "results/tables/GSE186003/gene_detection_universe.tsv"


cat("\n========================================\n")
cat("LOAD DATA\n")
cat("========================================\n")

obj <- readRDS(input_rds)

DefaultAssay(obj) <- "RNA"

counts <- LayerData(
    obj,
    assay = "RNA",
    layer = "counts"
)

cat("Genes :", nrow(counts), "\n")
cat("Cells :", ncol(counts), "\n")


# ------------------------------------------------------------
# Detection
# ------------------------------------------------------------

cat("\nCalculating gene detection...\n")

n_detected <- Matrix::rowSums(
    counts > 0
)

detection_pct <- (
    n_detected /
    ncol(counts)
) * 100


result <- data.frame(
    gene = rownames(counts),
    n_detected_cells =
        as.integer(n_detected),
    detection_pct =
        as.numeric(detection_pct),
    stringsAsFactors = FALSE
)


# ------------------------------------------------------------
# Basic QC
# ------------------------------------------------------------

cat("\n========================================\n")
cat("DETECTION UNIVERSE QC\n")
cat("========================================\n")

cat(
    "Total genes:",
    nrow(result),
    "\n"
)

cat(
    "Never detected:",
    sum(result$n_detected_cells == 0),
    "\n"
)

cat(
    "Detected >= 1 cell:",
    sum(result$n_detected_cells > 0),
    "\n"
)

cat(
    "Detected >= 1% cells:",
    sum(result$detection_pct >= 1),
    "\n"
)

cat(
    "Detected >= 10% cells:",
    sum(result$detection_pct >= 10),
    "\n"
)

cat(
    "Detected >= 50% cells:",
    sum(result$detection_pct >= 50),
    "\n"
)


# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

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


cat("\nMechanistic genes:\n\n")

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

print(
    result[
        match(
            mechanistic,
            result$gene
        ),
    ],
    row.names = FALSE
)

cat("\nSaved:", output_file, "\n")
cat("\nDone.\n")

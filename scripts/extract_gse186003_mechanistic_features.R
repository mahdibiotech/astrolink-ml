#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
})

# ============================================================
# AstroLink-ML
# GSE186003 — mechanistic metabolic features
#
# Expression source:
# RNA assay / normalized "data" layer stored in Seurat object
# ============================================================

input_rds <-
    "data/processed/GSE186003/astrolink_subset_v3_ucell.rds"

output_features <-
    "data/processed/GSE186003/mechanistic_features_v3.tsv"

output_detection <-
    "results/tables/GSE186003/mechanistic_gene_detection.tsv"


genes <- c(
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


# ------------------------------------------------------------
# Load
# ------------------------------------------------------------

cat("\n========================================\n")
cat("LOADING DATA\n")
cat("========================================\n")

obj <- readRDS(input_rds)

DefaultAssay(obj) <- "RNA"

cat("Cells:", ncol(obj), "\n")
cat("Genes:", nrow(obj), "\n")
cat(
    "RNA layers:",
    paste(Layers(obj[["RNA"]]), collapse = ", "),
    "\n"
)


# ------------------------------------------------------------
# Validate genes
# ------------------------------------------------------------

missing_genes <- setdiff(
    genes,
    rownames(obj[["RNA"]])
)

if (length(missing_genes) > 0) {
    stop(
        "Missing genes: ",
        paste(missing_genes, collapse = ", ")
    )
}

cat("\nAll 11 mechanistic genes are present.\n")


# ------------------------------------------------------------
# Extract normalized RNA expression
# ------------------------------------------------------------

expr <- LayerData(
    obj,
    assay = "RNA",
    layer = "data"
)

expr <- expr[
    genes,
    ,
    drop = FALSE
]


# ------------------------------------------------------------
# Alignment validation
# ------------------------------------------------------------

meta <- obj@meta.data

required_meta <- c(
    "orig.ident",
    "age",
    "cell_class"
)

missing_meta <- setdiff(
    required_meta,
    colnames(meta)
)

if (length(missing_meta) > 0) {
    stop(
        "Missing metadata: ",
        paste(missing_meta, collapse = ", ")
    )
}

if (!identical(
    colnames(expr),
    rownames(meta)
)) {
    stop(
        "Expression columns and metadata rows are not aligned."
    )
}

cat("Expression/metadata alignment: OK\n")


# ------------------------------------------------------------
# Cell-level feature matrix
# ------------------------------------------------------------

expr_dense <- as.matrix(expr)

features <- data.frame(
    cell_id = colnames(expr_dense),
    orig.ident = meta$orig.ident,
    age = meta$age,
    cell_class = meta$cell_class,
    t(expr_dense),
    check.names = FALSE,
    stringsAsFactors = FALSE
)


# ------------------------------------------------------------
# Global QC
# ------------------------------------------------------------

cat("\n========================================\n")
cat("GLOBAL EXPRESSION QC\n")
cat("========================================\n\n")

for (g in genes) {

    x <- features[[g]]

    cat(
        sprintf(
            "%-8s min=%7.4f median=%7.4f mean=%7.4f max=%7.4f zero=%6.2f%% NA=%d\n",
            g,
            min(x, na.rm = TRUE),
            median(x, na.rm = TRUE),
            mean(x, na.rm = TRUE),
            max(x, na.rm = TRUE),
            mean(x == 0, na.rm = TRUE) * 100,
            sum(is.na(x))
        )
    )
}


# ------------------------------------------------------------
# Detection by cell class
# ------------------------------------------------------------

classes <- c(
    "Astrocyte",
    "GABAergic_lineage",
    "GLUergic_lineage"
)

detection_rows <- list()

k <- 1

for (g in genes) {

    row <- data.frame(
        gene = g,
        detection_all =
            mean(features[[g]] > 0) * 100,
        stringsAsFactors = FALSE
    )

    for (class_name in classes) {

        idx <- (
            features$cell_class ==
            class_name
        )

        column_name <- paste0(
            "detection_",
            class_name
        )

        row[[column_name]] <- mean(
            features[[g]][idx] > 0
        ) * 100
    }

    detection_rows[[k]] <- row

    k <- k + 1
}


detection <- do.call(
    rbind,
    detection_rows
)


# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

dir.create(
    dirname(output_features),
    recursive = TRUE,
    showWarnings = FALSE
)

dir.create(
    dirname(output_detection),
    recursive = TRUE,
    showWarnings = FALSE
)

write.table(
    features,
    output_features,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    detection,
    output_detection,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ------------------------------------------------------------
# Report
# ------------------------------------------------------------

cat("\n========================================\n")
cat("DETECTION BY CELL CLASS (%)\n")
cat("========================================\n\n")

print(
    detection,
    row.names = FALSE,
    digits = 4
)

cat("\n========================================\n")
cat("OUTPUT FILES\n")
cat("========================================\n\n")

cat(
    "Features :",
    output_features,
    "\n"
)

cat(
    "Detection:",
    output_detection,
    "\n"
)

cat("\nDone.\n")

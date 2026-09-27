#!/usr/bin/env Rscript

# ============================================================
# AstroLink-ML
# GSE186003 — V3 metabolic signature detection QC
#
# Goal:
#   Evaluate how well genes from the V3 metabolic signatures
#   are detected in the scRNA-seq dataset:
#
#     - globally
#     - Astrocyte
#     - GABAergic lineage
#     - GLUergic lineage
#
# Important:
#   Detection means raw RNA count > 0.
#   This is a QC/descriptive analysis, not a statistical test.
# ============================================================


# ------------------------------------------------------------
# 1. Libraries
# ------------------------------------------------------------

suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
    library(dplyr)
})


# ------------------------------------------------------------
# 2. Input / output files
# ------------------------------------------------------------

object_file <- paste0(
    "data/processed/GSE186003/",
    "astrolink_subset.rds"
)

signature_file <- paste0(
    "config/signatures/",
    "v3_pathway_genes.tsv"
)

out_gene <- paste0(
    "results/tables/GSE186003/",
    "v3_signature_gene_detection.tsv"
)

out_pathway <- paste0(
    "results/tables/GSE186003/",
    "v3_signature_detection_summary.tsv"
)


# ------------------------------------------------------------
# 3. Create output directory if necessary
# ------------------------------------------------------------

dir.create(
    dirname(out_gene),
    recursive = TRUE,
    showWarnings = FALSE
)


# ------------------------------------------------------------
# 4. Check input files
# ------------------------------------------------------------

if (!file.exists(object_file)) {
    stop(
        "Seurat object not found: ",
        object_file
    )
}

if (!file.exists(signature_file)) {
    stop(
        "Signature file not found: ",
        signature_file
    )
}


# ------------------------------------------------------------
# 5. Load Seurat object
# ------------------------------------------------------------

cat("\n========================================\n")
cat("LOADING DATA\n")
cat("========================================\n\n")

cat("Loading Seurat object:\n")
cat(object_file, "\n\n")

obj <- readRDS(object_file)

cat("Object class :", class(obj)[1], "\n")
cat("Genes       :", nrow(obj), "\n")
cat("Cells       :", ncol(obj), "\n")
cat(
    "Assays      :",
    paste(Assays(obj), collapse = ", "),
    "\n"
)


# ------------------------------------------------------------
# 6. Load signature registry
# ------------------------------------------------------------

cat("\nLoading V3 signatures:\n")
cat(signature_file, "\n")

signatures <- read.delim(
    signature_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
)

required_signature_columns <- c(
    "feature_id",
    "gene",
    "present_in_dataset"
)

missing_columns <- setdiff(
    required_signature_columns,
    colnames(signatures)
)

if (length(missing_columns) > 0) {
    stop(
        "Missing columns in signature file: ",
        paste(missing_columns, collapse = ", ")
    )
}

cat(
    "Signature rows :",
    nrow(signatures),
    "\n"
)

cat(
    "Pathways       :",
    length(unique(signatures$feature_id)),
    "\n"
)


# ------------------------------------------------------------
# 7. Retrieve raw RNA counts
# ------------------------------------------------------------

cat("\n========================================\n")
cat("RNA COUNTS\n")
cat("========================================\n\n")

counts <- LayerData(
    obj,
    assay = "RNA",
    layer = "counts"
)

cat(
    "Matrix:",
    nrow(counts),
    "genes x",
    ncol(counts),
    "cells\n"
)


# ------------------------------------------------------------
# 8. Retrieve metadata
# ------------------------------------------------------------

meta <- obj@meta.data

if (!"cell_class" %in% colnames(meta)) {
    stop(
        "Column 'cell_class' is missing ",
        "from Seurat metadata."
    )
}

cat("\nCell classes in metadata:\n")

print(
    table(
        meta$cell_class,
        useNA = "ifany"
    )
)


# ------------------------------------------------------------
# 9. Check matrix / metadata alignment
# ------------------------------------------------------------

cat("\n========================================\n")
cat("CELL ALIGNMENT QC\n")
cat("========================================\n\n")

cat(
    "Counts cells   :",
    ncol(counts),
    "\n"
)

cat(
    "Metadata cells :",
    nrow(meta),
    "\n"
)

cat(
    "Identical order:",
    identical(
        colnames(counts),
        rownames(meta)
    ),
    "\n"
)

n_matched <- sum(
    colnames(counts) %in% rownames(meta)
)

cat(
    "Matched cells  :",
    n_matched,
    "/",
    ncol(counts),
    "\n"
)

if (n_matched != ncol(counts)) {
    stop(
        "Counts and metadata cell names ",
        "are not fully aligned."
    )
}


# ------------------------------------------------------------
# 10. Cell-class mapping
#
# Keep original biological annotations in the Seurat object,
# but use short names for output column names.
# ------------------------------------------------------------

class_map <- c(
    Astro = "Astrocyte",
    GABA  = "GABAergic_lineage",
    GLU   = "GLUergic_lineage"
)


# ------------------------------------------------------------
# 11. Validate cell classes
# ------------------------------------------------------------

cat("\n========================================\n")
cat("CELL CLASS QC\n")
cat("========================================\n\n")

for (short_name in names(class_map)) {

    original_name <- class_map[[short_name]]

    cells_meta <- rownames(meta)[
        meta$cell_class == original_name
    ]

    cells_valid <- intersect(
        cells_meta,
        colnames(counts)
    )

    cat(
        short_name,
        "(",
        original_name,
        "):",
        length(cells_valid),
        "cells\n"
    )

    if (length(cells_valid) == 0) {
        stop(
            "No cells found for cell class: ",
            original_name
        )
    }
}


# ------------------------------------------------------------
# 12. Convert present_in_dataset safely
#
# read.delim() may represent the column as logical,
# character, or another type depending on the file.
# ------------------------------------------------------------

present_flag <- signatures$present_in_dataset

if (is.logical(present_flag)) {

    signatures$present_flag <- present_flag

} else {

    signatures$present_flag <- toupper(
        trimws(
            as.character(present_flag)
        )
    ) %in% c(
        "TRUE",
        "T",
        "1",
        "YES"
    )
}


# ------------------------------------------------------------
# 13. Per-gene detection analysis
#
# Detection = percentage of cells with raw count > 0.
# ------------------------------------------------------------

cat("\n========================================\n")
cat("GENE DETECTION ANALYSIS\n")
cat("========================================\n")

results <- list()

result_index <- 1L

features <- unique(
    signatures$feature_id
)

for (feature in features) {

    cat(
        "\nProcessing:",
        feature,
        "\n"
    )

    genes <- signatures %>%
        filter(
            feature_id == feature,
            present_flag
        ) %>%
        pull(gene) %>%
        unique()

    # Extra safety:
    # retain only genes actually present in the count matrix.
    genes <- intersect(
        genes,
        rownames(counts)
    )

    cat(
        "Genes available:",
        length(genes),
        "\n"
    )

    if (length(genes) == 0) {

        warning(
            "No available genes for feature: ",
            feature
        )

        next
    }

    for (gene in genes) {

        # --------------------------------------------
        # Global detection
        # --------------------------------------------

        x_all <- counts[
            gene,
            ,
            drop = TRUE
        ]

        detection_all <- mean(
            x_all > 0
        ) * 100


        # --------------------------------------------
        # Start output row
        # --------------------------------------------

        row <- data.frame(
            feature_id = feature,
            gene = gene,
            detection_all = detection_all,
            stringsAsFactors = FALSE
        )


        # --------------------------------------------
        # Detection by cell class
        # --------------------------------------------

        for (short_name in names(class_map)) {

            original_name <- class_map[[short_name]]

            cells <- rownames(meta)[meta$cell_class == original_name]

            cells <- intersect(
                cells,
                colnames(counts)
            )

            if (length(cells) == 0) {
                stop(
                    "No cells found for cell class: ",
                    original_name
                )
            }

            x_class <- counts[
                gene,
                cells,
                drop = TRUE
            ]

            detection_class <- mean(
                x_class > 0
            ) * 100

            row[[paste0("detection_", short_name)]] <- detection_class
        }


        # --------------------------------------------
        # Store result
        # --------------------------------------------

        results[[result_index]] <- row

        result_index <- result_index + 1L
    }
}


# ------------------------------------------------------------
# 14. Combine per-gene results
# ------------------------------------------------------------

gene_detection <- bind_rows(
    results
)

if (nrow(gene_detection) == 0) {
    stop(
        "No gene detection results were generated."
    )
}


# ------------------------------------------------------------
# 15. Check for unexpected NA values
# ------------------------------------------------------------

detection_columns <- c(
    "detection_all",
    "detection_Astro",
    "detection_GABA",
    "detection_GLU"
)

na_counts <- colSums(
    is.na(
        gene_detection[
            detection_columns
        ]
    )
)

cat("\n========================================\n")
cat("NA QC\n")
cat("========================================\n\n")

print(na_counts)

if (any(na_counts > 0)) {

    warning(
        "Unexpected NA values detected ",
        "in detection results."
    )

} else {

    cat(
        "\nOK: no NA values in detection columns.\n"
    )
}


# ------------------------------------------------------------
# 16. Pathway-level summary
#
# 10% is used as a descriptive QC threshold only.
# It is NOT an automatic biological exclusion threshold.
# ------------------------------------------------------------

summary_detection <- gene_detection %>%
    group_by(feature_id) %>%
    summarise(

        n_genes = n(),

        median_detection_all =
            median(
                detection_all,
                na.rm = TRUE
            ),

        median_detection_Astro =
            median(
                detection_Astro,
                na.rm = TRUE
            ),

        median_detection_GABA =
            median(
                detection_GABA,
                na.rm = TRUE
            ),

        median_detection_GLU =
            median(
                detection_GLU,
                na.rm = TRUE
            ),

        genes_detected_10pct_all =
            sum(
                detection_all >= 10,
                na.rm = TRUE
            ),

        genes_detected_10pct_Astro =
            sum(
                detection_Astro >= 10,
                na.rm = TRUE
            ),

        genes_detected_10pct_GABA =
            sum(
                detection_GABA >= 10,
                na.rm = TRUE
            ),

        genes_detected_10pct_GLU =
            sum(
                detection_GLU >= 10,
                na.rm = TRUE
            ),

        .groups = "drop"
    )


# ------------------------------------------------------------
# 17. Save per-gene table
# ------------------------------------------------------------

write.table(
    gene_detection,
    out_gene,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ------------------------------------------------------------
# 18. Save pathway summary
# ------------------------------------------------------------

write.table(
    summary_detection,
    out_pathway,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ------------------------------------------------------------
# 19. Display final summary
# ------------------------------------------------------------

cat("\n========================================\n")
cat("PATHWAY DETECTION SUMMARY\n")
cat("========================================\n\n")

print(
    summary_detection,
    n = Inf,
    width = Inf
)


# ------------------------------------------------------------
# 20. Final information
# ------------------------------------------------------------

cat("\n========================================\n")
cat("OUTPUT FILES\n")
cat("========================================\n\n")

cat(
    "Per-gene detection:\n",
    out_gene,
    "\n\n"
)

cat(
    "Pathway summary:\n",
    out_pathway,
    "\n"
)

cat("\nDone.\n")

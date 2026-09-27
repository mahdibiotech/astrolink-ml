#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(UCell)
    library(dplyr)
})

# ============================================================
# AstroLink-ML
# GSE186003 — V3 pathway scoring with UCell
# ============================================================

input_rds <-
    "data/processed/GSE186003/astrolink_subset.rds"

signature_file <-
    "config/signatures/v3_pathway_genes.tsv"

output_scores <-
    "data/processed/GSE186003/cell_metabolic_scores_v3_ucell.tsv"

output_rds <-
    "data/processed/GSE186003/astrolink_subset_v3_ucell.rds"

output_summary <-
    "results/tables/GSE186003/v3_ucell_scores_by_age_cellclass.tsv"


# ------------------------------------------------------------
# Load data
# ------------------------------------------------------------

cat("\n========================================\n")
cat("LOADING DATA\n")
cat("========================================\n")

obj <- readRDS(input_rds)

sig <- read.delim(
    signature_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
)

cat("Cells :", ncol(obj), "\n")
cat("Genes :", nrow(obj), "\n")


# ------------------------------------------------------------
# Convert presence flag safely
# ------------------------------------------------------------

if (is.logical(sig$present_in_dataset)) {

    sig$present_flag <-
        sig$present_in_dataset

} else {

    sig$present_flag <-
        toupper(
            trimws(
                as.character(
                    sig$present_in_dataset
                )
            )
        ) %in% c(
            "TRUE",
            "T",
            "1",
            "YES"
        )
}


# ------------------------------------------------------------
# Build UCell signatures
# ------------------------------------------------------------

features <- unique(sig$feature_id)

signatures <- lapply(
    features,
    function(feature) {

        genes <- sig$gene[
            sig$feature_id == feature &
            sig$present_flag
        ]

        genes <- unique(genes)

        intersect(
            genes,
            rownames(obj[["RNA"]])
        )
    }
)

names(signatures) <- features


# ------------------------------------------------------------
# Display signature sizes
# ------------------------------------------------------------

cat("\n========================================\n")
cat("UCELL SIGNATURES\n")
cat("========================================\n\n")

for (feature in names(signatures)) {

    cat(
        sprintf(
            "%-35s %4d genes\n",
            feature,
            length(signatures[[feature]])
        )
    )
}


# ------------------------------------------------------------
# Safety check
# ------------------------------------------------------------

empty_signatures <- names(signatures)[
    lengths(signatures) == 0
]

if (length(empty_signatures) > 0) {

    stop(
        "Empty signatures detected: ",
        paste(
            empty_signatures,
            collapse = ", "
        )
    )
}


# ------------------------------------------------------------
# UCell scoring
#
# UCell is rank-based.
# We explicitly score the RNA assay, not integrated.
# ------------------------------------------------------------

DefaultAssay(obj) <- "RNA"

cat("\n========================================\n")
cat("RUNNING UCELL\n")
cat("========================================\n\n")

obj <- AddModuleScore_UCell(
    obj,
    features = signatures,
    assay = "RNA",
    slot = "counts",
    name = "_UCell"
)


# ------------------------------------------------------------
# Identify generated UCell columns
# ------------------------------------------------------------

ucell_columns <- grep(
    "_UCell$",
    colnames(obj@meta.data),
    value = TRUE
)

cat(
    "Generated UCell columns:",
    length(ucell_columns),
    "\n"
)

print(ucell_columns)

if (length(ucell_columns) != length(signatures)) {

    warning(
        "Expected ",
        length(signatures),
        " UCell columns but found ",
        length(ucell_columns)
    )
}


# ------------------------------------------------------------
# Build per-cell output table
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
        "Missing metadata columns: ",
        paste(
            missing_meta,
            collapse = ", "
        )
    )
}


scores <- data.frame(
    cell_id = rownames(meta),
    meta[
        ,
        required_meta,
        drop = FALSE
    ],
    meta[
        ,
        ucell_columns,
        drop = FALSE
    ],
    check.names = FALSE
)


# ------------------------------------------------------------
# Validate UCell values
# ------------------------------------------------------------

cat("\n========================================\n")
cat("SCORE QC\n")
cat("========================================\n\n")

for (column in ucell_columns) {

    x <- scores[[column]]

    cat(
        sprintf(
            "%-45s min=%8.5f  median=%8.5f  max=%8.5f  NA=%d\n",
            column,
            min(x, na.rm = TRUE),
            median(x, na.rm = TRUE),
            max(x, na.rm = TRUE),
            sum(is.na(x))
        )
    )
}


# ------------------------------------------------------------
# Group summary
#
# Descriptive only:
# cells are not treated as independent biological replicates.
# ------------------------------------------------------------

summary_table <- scores %>%
    group_by(
        age,
        cell_class
    ) %>%
    summarise(
        n_cells = n(),
        across(
            all_of(ucell_columns),
            list(
                mean = ~mean(.x, na.rm = TRUE),
                median = ~median(.x, na.rm = TRUE)
            )
        ),
        .groups = "drop"
    )


# ------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------

dir.create(
    dirname(output_scores),
    recursive = TRUE,
    showWarnings = FALSE
)

dir.create(
    dirname(output_summary),
    recursive = TRUE,
    showWarnings = FALSE
)

write.table(
    scores,
    output_scores,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    summary_table,
    output_summary,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

saveRDS(
    obj,
    output_rds
)


# ------------------------------------------------------------
# Final report
# ------------------------------------------------------------

cat("\n========================================\n")
cat("SUMMARY\n")
cat("========================================\n\n")

print(
    summary_table,
    n = Inf,
    width = Inf
)

cat("\n========================================\n")
cat("OUTPUT FILES\n")
cat("========================================\n\n")

cat("Scores : ", output_scores, "\n")
cat("RDS    : ", output_rds, "\n")
cat("Summary: ", output_summary, "\n")

cat("\nDone.\n")

#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(UCell)
})

# ============================================================
# AstroLink-ML
# UCell scoring of matched random pathway architectures
#
# 200 null architectures × 6 pathways = 1200 signatures
#
# Same RNA assay / counts layer / maxRank as observed V3.
# ============================================================

input_rds <-
    "data/processed/GSE186003/astrolink_subset_v3_ucell.rds"

architecture_file <-
    "results/null/GSE186003/v3_matched_pathway_architectures/matched_pathway_architectures.tsv.gz"

output_scores <-
    "data/processed/GSE186003/v3_matched_pathway_null_ucell_scores.tsv.gz"

output_qc <-
    "results/tables/GSE186003/v3_matched_pathway_null_ucell_qc.tsv"


PRIMARY <- c(
    "glycolysis",
    "tca_cycle",
    "oxidative_phosphorylation",
    "glutamate_glutamine_metabolism",
    "lactate_metabolism",
    "monocarboxylate_transport"
)


# ------------------------------------------------------------
# Load
# ------------------------------------------------------------

cat("\n========================================\n")
cat("LOAD DATA\n")
cat("========================================\n")

obj <- readRDS(input_rds)

DefaultAssay(obj) <- "RNA"

arch <- read.delim(
    gzfile(architecture_file),
    stringsAsFactors = FALSE
)

cat("Cells:", ncol(obj), "\n")
cat("Architecture rows:", nrow(arch), "\n")
cat("Iterations:", length(unique(arch$iteration)), "\n")


# ------------------------------------------------------------
# Validate architecture
# ------------------------------------------------------------

if (length(unique(arch$iteration)) != 200) {
    stop("Expected exactly 200 null iterations.")
}

if (!all(unique(arch$feature_id) %in% PRIMARY)) {
    stop("Unexpected pathway names in null architectures.")
}


# ------------------------------------------------------------
# Construct UCell signature list
# ------------------------------------------------------------

cat("\n========================================\n")
cat("BUILD SIGNATURE LIST\n")
cat("========================================\n")


arch$signature_id <- sprintf(
    "null%03d__%s",
    arch$iteration,
    arch$feature_id
)


signature_list <- split(
    arch$control_gene,
    arch$signature_id
)

signature_list <- lapply(
    signature_list,
    unique
)


cat(
    "Total signatures:",
    length(signature_list),
    "\n"
)


expected_n <- 200 * length(PRIMARY)

if (length(signature_list) != expected_n) {
    stop(
        paste(
            "Expected",
            expected_n,
            "signatures but found",
            length(signature_list)
        )
    )
}


# ------------------------------------------------------------
# Signature size QC
# ------------------------------------------------------------

sizes <- data.frame(
    signature_id = names(signature_list),
    n_genes = vapply(
        signature_list,
        length,
        integer(1)
    ),
    stringsAsFactors = FALSE
)

sizes$iteration <- as.integer(
    sub(
        "^null([0-9]{3})__.*$",
        "\\1",
        sizes$signature_id
    )
)

sizes$feature_id <- sub(
    "^null[0-9]{3}__",
    "",
    sizes$signature_id
)


cat("\nSignature size summary:\n")

print(
    aggregate(
        n_genes ~ feature_id,
        data = sizes,
        FUN = function(x) {
            paste(
                min(x),
                median(x),
                max(x),
                sep = "/"
            )
        }
    )
)


# ------------------------------------------------------------
# UCell
#
# Same settings as observed V3:
# assay = RNA
# slot = counts
# maxRank = 1500
# ------------------------------------------------------------

cat("\n========================================\n")
cat("UCELL SCORING\n")
cat("========================================\n")

cat(
    "Scoring",
    length(signature_list),
    "null signatures...\n"
)


obj <- AddModuleScore_UCell(
    obj,
    features = signature_list,
    assay = "RNA",
    slot = "counts",
    maxRank = 1500,
    name = "_UCell"
)


cat("UCell scoring complete.\n")


# ------------------------------------------------------------
# Identify generated score columns
# ------------------------------------------------------------

expected_score_columns <- paste0(
    names(signature_list),
    "_UCell"
)

missing_scores <- setdiff(
    expected_score_columns,
    colnames(obj@meta.data)
)

if (length(missing_scores) > 0) {
    stop(
        paste(
            "Missing UCell columns:",
            paste(
                head(missing_scores, 10),
                collapse = ", "
            )
        )
    )
}


# ------------------------------------------------------------
# Export
# ------------------------------------------------------------

meta <- obj@meta.data

out <- data.frame(
    cell_id = rownames(meta),
    orig.ident = meta$orig.ident,
    age = meta$age,
    cell_class = meta$cell_class,
    meta[
        ,
        expected_score_columns,
        drop = FALSE
    ],
    check.names = FALSE,
    stringsAsFactors = FALSE
)


gz <- gzfile(
    output_scores,
    open = "wt"
)

write.table(
    out,
    gz,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

close(gz)


write.table(
    sizes,
    output_qc,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ------------------------------------------------------------
# Score QC
# ------------------------------------------------------------

score_matrix <- as.matrix(
    out[
        ,
        expected_score_columns,
        drop = FALSE
    ]
)


cat("\n========================================\n")
cat("SCORE QC\n")
cat("========================================\n")

cat(
    "Output dimensions:",
    nrow(out),
    "x",
    ncol(out),
    "\n"
)

cat(
    "NA scores:",
    sum(is.na(score_matrix)),
    "\n"
)

cat(
    "Score min:",
    min(score_matrix, na.rm = TRUE),
    "\n"
)

cat(
    "Score median:",
    median(score_matrix, na.rm = TRUE),
    "\n"
)

cat(
    "Score max:",
    max(score_matrix, na.rm = TRUE),
    "\n"
)


cat("\nSaved:\n")
cat(output_scores, "\n")
cat(output_qc, "\n")

cat("\nDone.\n")

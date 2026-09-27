#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
})

input_rds <-
    "data/processed/GSE154208/gse154208_normalized_full.rds"

output_cell <-
    "results/tables/GSE154208/lineage_gating_cell_metrics.tsv.gz"

output_summary <-
    "results/tables/GSE154208/lineage_gating_sensitivity.tsv"


# ============================================================
# Marker definitions
# ============================================================

astro_genes <- c(
    "Aqp4",
    "Aldoc",
    "Slc1a2",
    "Slc1a3",
    "Glul"
)

micro_genes <- c(
    "P2ry12",
    "Cx3cr1",
    "Tmem119",
    "Aif1"
)

neuronal_genes <- c(
    "Snap25",
    "Syt1",
    "Rbfox3",
    "Dcx"
)

inhibitory_genes <- c(
    "Gad1",
    "Gad2",
    "Slc32a1",
    "Dlx2",
    "Dlx5"
)


# ============================================================
# Load object
# ============================================================

obj <- readRDS(input_rds)

DefaultAssay(obj) <- "RNA"

cat("\n========================================\n")
cat("FULL NORMALIZED DATASET\n")
cat("========================================\n")

cat("Cells:", ncol(obj), "\n")
cat("Genes:", nrow(obj), "\n")


all_genes <- unique(
    c(
        astro_genes,
        micro_genes,
        neuronal_genes,
        inhibitory_genes
    )
)

missing <- setdiff(
    all_genes,
    rownames(obj)
)

if (length(missing) > 0) {

    stop(
        paste(
            "Missing genes:",
            paste(missing, collapse = ", ")
        )
    )
}


# ============================================================
# Retrieve sparse normalized RNA expression
# ============================================================

expr <- LayerData(
    obj,
    assay = "RNA",
    layer = "data"
)

expr <- expr[
    all_genes,
    ,
    drop = FALSE
]


# ============================================================
# Detection counts
# ============================================================

detected <- expr > 0


count_detected <- function(genes) {

    Matrix::colSums(
        detected[
            genes,
            ,
            drop = FALSE
        ]
    )
}


mean_expression <- function(genes) {

    Matrix::colMeans(
        expr[
            genes,
            ,
            drop = FALSE
        ]
    )
}


astro_n <-
    count_detected(astro_genes)

micro_n <-
    count_detected(micro_genes)

neuronal_n <-
    count_detected(neuronal_genes)

inhibitory_n <-
    count_detected(inhibitory_genes)


astro_mean <-
    mean_expression(astro_genes)

micro_mean <-
    mean_expression(micro_genes)

neuronal_mean <-
    mean_expression(neuronal_genes)

inhibitory_mean <-
    mean_expression(inhibitory_genes)


# ============================================================
# Per-cell table
# ============================================================

meta <- obj@meta.data

cell_df <- data.frame(

    cell = colnames(obj),

    sample_id =
        as.character(meta$sample_id),

    condition =
        as.character(meta$condition),

    astro_detected =
        as.integer(astro_n),

    micro_detected =
        as.integer(micro_n),

    neuronal_detected =
        as.integer(neuronal_n),

    inhibitory_detected =
        as.integer(inhibitory_n),

    astro_mean =
        as.numeric(astro_mean),

    micro_mean =
        as.numeric(micro_mean),

    neuronal_mean =
        as.numeric(neuronal_mean),

    inhibitory_mean =
        as.numeric(inhibitory_mean),

    stringsAsFactors = FALSE
)


# ============================================================
# Candidate gating rules
# ============================================================

# ASTRO
#
# lenient:
#   >=3/5 astro markers
#   <=2/4 microglial markers
#
# balanced:
#   >=3/5 astro
#   <=1/4 microglia
#   <=1/4 neuronal
#
# strict:
#   >=4/5 astro
#   <=1/4 microglia
#   <=1/4 neuronal

cell_df$astro_lenient <- (
    cell_df$astro_detected >= 3 &
    cell_df$micro_detected <= 2
)

cell_df$astro_balanced <- (
    cell_df$astro_detected >= 3 &
    cell_df$micro_detected <= 1 &
    cell_df$neuronal_detected <= 1
)

cell_df$astro_strict <- (
    cell_df$astro_detected >= 4 &
    cell_df$micro_detected <= 1 &
    cell_df$neuronal_detected <= 1
)


# NEURONAL
#
# lenient:
#   >=1 neuronal marker
#   <=2 microglial markers
#
# balanced:
#   >=2 neuronal
#   <=1 microglia
#   <=2 astro
#
# strict:
#   >=2 neuronal
#   0 microglia
#   <=1 astro

cell_df$neuronal_lenient <- (
    cell_df$neuronal_detected >= 1 &
    cell_df$micro_detected <= 2
)

cell_df$neuronal_balanced <- (
    cell_df$neuronal_detected >= 2 &
    cell_df$micro_detected <= 1 &
    cell_df$astro_detected <= 2
)

cell_df$neuronal_strict <- (
    cell_df$neuronal_detected >= 2 &
    cell_df$micro_detected == 0 &
    cell_df$astro_detected <= 1
)


# ------------------------------------------------------------
# Inhibitory-lineage subset
# ------------------------------------------------------------

cell_df$inhibitory_balanced <- (
    cell_df$neuronal_balanced &
    cell_df$inhibitory_detected >= 2
)

cell_df$inhibitory_strict <- (
    cell_df$neuronal_strict &
    cell_df$inhibitory_detected >= 2
)


# ============================================================
# Export per-cell metrics
# ============================================================

write.table(
    cell_df,
    gzfile(output_cell),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# Sensitivity summary
# ============================================================

rules <- c(
    "astro_lenient",
    "astro_balanced",
    "astro_strict",
    "neuronal_lenient",
    "neuronal_balanced",
    "neuronal_strict",
    "inhibitory_balanced",
    "inhibitory_strict"
)


rows <- list()
k <- 1


for (rule in rules) {

    for (sample_id in sort(unique(cell_df$sample_id))) {

        x <- cell_df[
            cell_df$sample_id == sample_id,
            ,
            drop = FALSE
        ]

        keep <- x[[rule]]

        rows[[k]] <- data.frame(

            rule = rule,

            sample_id = sample_id,

            condition =
                unique(x$condition),

            n_total =
                nrow(x),

            n_selected =
                sum(keep),

            selected_pct =
                100 * mean(keep),

            median_astro_detected =
                if (sum(keep) > 0)
                    median(x$astro_detected[keep])
                else NA,

            median_micro_detected =
                if (sum(keep) > 0)
                    median(x$micro_detected[keep])
                else NA,

            median_neuronal_detected =
                if (sum(keep) > 0)
                    median(x$neuronal_detected[keep])
                else NA,

            median_inhibitory_detected =
                if (sum(keep) > 0)
                    median(x$inhibitory_detected[keep])
                else NA,

            stringsAsFactors = FALSE
        )

        k <- k + 1
    }
}


summary_df <- do.call(
    rbind,
    rows
)


write.table(
    summary_df,
    output_summary,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# Console report
# ============================================================

cat("\n========================================\n")
cat("GATING SENSITIVITY\n")
cat("========================================\n")


for (rule in rules) {

    cat(
        "\n---",
        rule,
        "---\n"
    )

    z <- summary_df[
        summary_df$rule == rule,
        ,
        drop = FALSE
    ]

    print(
        z[
            ,
            c(
                "sample_id",
                "condition",
                "n_total",
                "n_selected",
                "selected_pct"
            )
        ],
        row.names = FALSE,
        digits = 4
    )
}


cat("\n========================================\n")
cat("TOTAL SELECTED\n")
cat("========================================\n")


for (rule in rules) {

    n <- sum(
        cell_df[[rule]]
    )

    cat(
        rule,
        ":",
        n,
        "\n"
    )
}


cat("\nSaved:\n")
cat(output_cell, "\n")
cat(output_summary, "\n")

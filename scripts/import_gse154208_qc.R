#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
    library(ggplot2)
})

# ============================================================
# AstroLink-ML
# GSE154208 external perturbation dataset
#
# Experimental design:
#   104, 105 = CNO
#   106, 107 = Saccharin control
#
# IMPORTANT:
# No biological QC filtering is applied here.
# First inspect the distributions, then define thresholds.
# ============================================================

raw_dir <- "data/raw/GSE154208"

output_dir <- "data/processed/GSE154208"
table_dir  <- "results/tables/GSE154208"
figure_dir <- "results/figures/GSE154208"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------
# Sample metadata
# ------------------------------------------------------------

sample_info <- data.frame(
    sample_id = c(
        "104",
        "105",
        "106",
        "107"
    ),

    condition = c(
        "CNO",
        "CNO",
        "Saccharin",
        "Saccharin"
    ),

    treatment_class = c(
        "astrocyte_activation",
        "astrocyte_activation",
        "control",
        "control"
    ),

    stringsAsFactors = FALSE
)


write.table(
    sample_info,
    file.path(
        table_dir,
        "sample_metadata.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ------------------------------------------------------------
# Import individual 10x matrices
# ------------------------------------------------------------

objects <- list()


for (i in seq_len(nrow(sample_info))) {

    sample_id <- sample_info$sample_id[i]

    condition <- sample_info$condition[i]

    treatment_class <-
        sample_info$treatment_class[i]


    cat("\n========================================\n")
    cat("IMPORT SAMPLE", sample_id, "\n")
    cat("========================================\n")


    sample_dir <- file.path(
        raw_dir,
        sample_id
    )


    counts <- Read10X(
        data.dir = sample_dir,
        gene.column = 2,
        unique.features = TRUE
    )


    cat(
        "Raw matrix:",
        nrow(counts),
        "genes x",
        ncol(counts),
        "cells\n"
    )


    # No cell-level filtering yet.
    obj <- CreateSeuratObject(
        counts = counts,
        project = paste0(
            "GSE154208_",
            sample_id
        ),
        min.cells = 0,
        min.features = 0
    )


    # Prefix barcodes to guarantee global uniqueness.
    obj <- RenameCells(
        obj,
        add.cell.id = sample_id
    )


    obj$sample_id <- sample_id
    obj$condition <- condition
    obj$treatment_class <- treatment_class


    # Mouse mitochondrial genes usually begin "mt-".
    obj[["percent.mt"]] <- PercentageFeatureSet(
        obj,
        pattern = "^mt-"
    )


    objects[[sample_id]] <- obj


    cat(
        "Seurat cells:",
        ncol(obj),
        "\n"
    )

    cat(
        "Seurat genes:",
        nrow(obj),
        "\n"
    )

    cat(
        "Median nFeature_RNA:",
        median(obj$nFeature_RNA),
        "\n"
    )

    cat(
        "Median nCount_RNA:",
        median(obj$nCount_RNA),
        "\n"
    )

    cat(
        "Median percent.mt:",
        median(obj$percent.mt),
        "\n"
    )
}


# ------------------------------------------------------------
# Merge samples
# ------------------------------------------------------------

cat("\n========================================\n")
cat("MERGE\n")
cat("========================================\n")


merged <- merge(
    x = objects[[1]],
    y = objects[2:length(objects)],
    project = "GSE154208"
)


cat(
    "Merged genes:",
    nrow(merged),
    "\n"
)

cat(
    "Merged cells:",
    ncol(merged),
    "\n"
)


# ------------------------------------------------------------
# Verify metadata
# ------------------------------------------------------------

cat("\nCells per sample:\n")
print(
    table(
        merged$sample_id
    )
)

cat("\nCells per condition:\n")
print(
    table(
        merged$condition
    )
)


# ------------------------------------------------------------
# QC summary
# ------------------------------------------------------------

meta <- merged@meta.data


quantile_string <- function(x) {

    q <- quantile(
        x,
        probs = c(
            0,
            0.01,
            0.05,
            0.25,
            0.50,
            0.75,
            0.95,
            0.99,
            1
        ),
        na.rm = TRUE
    )

    paste(
        names(q),
        round(
            as.numeric(q),
            3
        ),
        sep = "=",
        collapse = ";"
    )
}


qc_rows <- list()


for (sample_id in sample_info$sample_id) {

    x <- meta[
        meta$sample_id == sample_id,
        ,
        drop = FALSE
    ]


    qc_rows[[sample_id]] <- data.frame(

        sample_id = sample_id,

        condition =
            unique(x$condition),

        n_cells =
            nrow(x),

        median_nFeature_RNA =
            median(x$nFeature_RNA),

        median_nCount_RNA =
            median(x$nCount_RNA),

        median_percent_mt =
            median(x$percent.mt),

        mean_nFeature_RNA =
            mean(x$nFeature_RNA),

        mean_nCount_RNA =
            mean(x$nCount_RNA),

        mean_percent_mt =
            mean(x$percent.mt),

        nFeature_quantiles =
            quantile_string(
                x$nFeature_RNA
            ),

        nCount_quantiles =
            quantile_string(
                x$nCount_RNA
            ),

        percent_mt_quantiles =
            quantile_string(
                x$percent.mt
            ),

        stringsAsFactors = FALSE
    )
}


qc <- do.call(
    rbind,
    qc_rows
)


write.table(
    qc,
    file.path(
        table_dir,
        "raw_qc_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ------------------------------------------------------------
# Mitochondrial feature sanity check
# ------------------------------------------------------------

mt_genes <- grep(
    "^mt-",
    rownames(merged),
    value = TRUE
)


cat("\n========================================\n")
cat("MITOCHONDRIAL GENES\n")
cat("========================================\n")

cat(
    "Number matching ^mt-:",
    length(mt_genes),
    "\n"
)

cat(
    "First mitochondrial genes:\n"
)

print(
    head(
        mt_genes,
        20
    )
)


# ------------------------------------------------------------
# QC figures
# ------------------------------------------------------------

p1 <- VlnPlot(
    merged,
    features = c(
        "nFeature_RNA",
        "nCount_RNA",
        "percent.mt"
    ),
    group.by = "sample_id",
    pt.size = 0,
    ncol = 3
)


ggsave(
    filename = file.path(
        figure_dir,
        "raw_qc_violin.png"
    ),
    plot = p1,
    width = 12,
    height = 5,
    dpi = 300
)


ggsave(
    filename = file.path(
        figure_dir,
        "raw_qc_violin.pdf"
    ),
    plot = p1,
    width = 12,
    height = 5
)


p2 <- FeatureScatter(
    merged,
    feature1 = "nCount_RNA",
    feature2 = "nFeature_RNA",
    group.by = "sample_id"
)


ggsave(
    filename = file.path(
        figure_dir,
        "raw_qc_counts_vs_features.png"
    ),
    plot = p2,
    width = 8,
    height = 6,
    dpi = 300
)


# ------------------------------------------------------------
# Save unfiltered merged object
# ------------------------------------------------------------

saveRDS(
    merged,
    file.path(
        output_dir,
        "gse154208_raw_merged.rds"
    )
)


# ------------------------------------------------------------
# Final report
# ------------------------------------------------------------

cat("\n========================================\n")
cat("QC SUMMARY\n")
cat("========================================\n\n")

print(
    qc[
        ,
        c(
            "sample_id",
            "condition",
            "n_cells",
            "median_nFeature_RNA",
            "median_nCount_RNA",
            "median_percent_mt"
        )
    ],
    row.names = FALSE
)


cat("\nSaved:\n")

cat(
    file.path(
        output_dir,
        "gse154208_raw_merged.rds"
    ),
    "\n"
)

cat(
    file.path(
        table_dir,
        "raw_qc_summary.tsv"
    ),
    "\n"
)

cat(
    file.path(
        figure_dir,
        "raw_qc_violin.png"
    ),
    "\n"
)

cat("\nDone.\n")

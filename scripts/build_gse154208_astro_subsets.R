#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
})

object_file <-
    "data/processed/GSE154208/gse154208_normalized_full.rds"

gating_file <-
    "results/tables/GSE154208/lineage_gating_cell_metrics.tsv.gz"

output_dir <-
    "data/processed/GSE154208"

table_dir <-
    "results/tables/GSE154208"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

dir.create(
    table_dir,
    recursive = TRUE,
    showWarnings = FALSE
)


# ============================================================
# Load
# ============================================================

obj <- readRDS(object_file)

gate <- read.delim(
    gzfile(gating_file),
    check.names = FALSE
)

stopifnot(
    all(gate$cell %in% colnames(obj))
)


# ============================================================
# Build subsets
# ============================================================

rules <- c(
    "astro_lenient",
    "astro_balanced",
    "astro_strict"
)

summary_rows <- list()

k <- 1


for (rule in rules) {

    selected <- gate$cell[
        gate[[rule]]
    ]

    sub <- subset(
        obj,
        cells = selected
    )

    sub$astro_gate <- rule

    output_file <- file.path(
        output_dir,
        paste0(
            "gse154208_",
            rule,
            ".rds"
        )
    )

    saveRDS(
        sub,
        output_file
    )

    meta <- sub@meta.data

    for (sample_id in sort(unique(meta$sample_id))) {

        x <- meta[
            meta$sample_id == sample_id,
            ,
            drop = FALSE
        ]

        summary_rows[[k]] <- data.frame(

            gate = rule,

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

            stringsAsFactors = FALSE
        )

        k <- k + 1
    }


    cat(
        "\n",
        rule,
        ": ",
        ncol(sub),
        " cells\n",
        sep = ""
    )

    print(
        table(
            sub$sample_id,
            sub$condition
        )
    )
}


summary_df <- do.call(
    rbind,
    summary_rows
)


write.table(
    summary_df,
    file.path(
        table_dir,
        "astro_gate_sample_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


cat("\n========================================\n")
cat("ASTROCYTE SUBSETS COMPLETE\n")
cat("========================================\n")

print(
    summary_df,
    row.names = FALSE
)

cat("\nDone.\n")

#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
})

input_rds <-
    "data/processed/GSE154208/gse154208_raw_merged.rds"

output_file <-
    "results/tables/GSE154208/qc_filter_sensitivity.tsv"

obj <- readRDS(input_rds)

meta <- obj@meta.data


filters <- list(

    lenient = list(
        min_features = 250,
        max_features = 3000,
        max_counts   = 12000,
        max_mt       = 20
    ),

    balanced = list(
        min_features = 300,
        max_features = 2500,
        max_counts   = 10000,
        max_mt       = 15
    ),

    conservative = list(
        min_features = 400,
        max_features = 2000,
        max_counts   = 8000,
        max_mt       = 10
    )
)


rows <- list()
k <- 1


for (filter_name in names(filters)) {

    f <- filters[[filter_name]]

    keep <- (
        meta$nFeature_RNA >= f$min_features &
        meta$nFeature_RNA <= f$max_features &
        meta$nCount_RNA   <= f$max_counts &
        meta$percent.mt   <  f$max_mt
    )


    for (sample_id in sort(unique(meta$sample_id))) {

        idx <- meta$sample_id == sample_id

        n_before <- sum(idx)

        n_after <- sum(idx & keep)

        rows[[k]] <- data.frame(

            filter = filter_name,

            sample_id = sample_id,

            condition =
                unique(meta$condition[idx]),

            n_before = n_before,

            n_after = n_after,

            n_removed =
                n_before - n_after,

            retention_pct =
                100 * n_after / n_before,

            min_features =
                f$min_features,

            max_features =
                f$max_features,

            max_counts =
                f$max_counts,

            max_mt =
                f$max_mt,

            stringsAsFactors = FALSE
        )

        k <- k + 1
    }
}


result <- do.call(
    rbind,
    rows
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


cat("\n========================================\n")
cat("QC FILTER SENSITIVITY\n")
cat("========================================\n\n")

print(
    result,
    row.names = FALSE,
    digits = 4
)


cat("\n========================================\n")
cat("CONDITION-LEVEL RETENTION\n")
cat("========================================\n\n")


for (filter_name in names(filters)) {

    x <- result[
        result$filter == filter_name,
    ]

    cat("\n", filter_name, "\n", sep = "")

    for (condition in unique(x$condition)) {

        y <- x[
            x$condition == condition,
        ]

        before <- sum(y$n_before)
        after  <- sum(y$n_after)

        cat(
            condition,
            ":",
            after,
            "/",
            before,
            sprintf(
                "(%.2f%% retained)",
                100 * after / before
            ),
            "\n"
        )
    }
}


cat("\nSaved:", output_file, "\n")

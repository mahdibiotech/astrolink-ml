#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(UCell)
    library(dplyr)
})


# ============================================================
# AstroLink-ML
# GSE154208 — astrocyte metabolic pathway scoring
#
# Same pathway representation as GSE186003 V3.
#
# Primary analysis:
#   astro_balanced
#
# Sensitivity:
#   astro_lenient
#   astro_strict
#
# IMPORTANT:
# UCell signatures are reconstructed against the genes
# actually present in GSE154208.
# ============================================================


signature_file <-
    "config/signatures/v3_pathway_genes.tsv"

processed_dir <-
    "data/processed/GSE154208"

table_dir <-
    "results/tables/GSE154208"

dir.create(
    table_dir,
    recursive = TRUE,
    showWarnings = FALSE
)


gates <- c(
    "astro_lenient",
    "astro_balanced",
    "astro_strict"
)


primary_pathways <- c(
    "glycolysis",
    "tca_cycle",
    "oxidative_phosphorylation",
    "glutamate_glutamine_metabolism",
    "lactate_metabolism",
    "monocarboxylate_transport"
)


# ============================================================
# Read signature definition
# ============================================================

sig <- read.delim(
    signature_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
)


required_columns <- c(
    "feature_id",
    "gene"
)

missing_columns <- setdiff(
    required_columns,
    colnames(sig)
)

if (length(missing_columns) > 0) {

    stop(
        paste(
            "Missing columns in signature file:",
            paste(
                missing_columns,
                collapse = ", "
            )
        )
    )
}


cat("\n========================================\n")
cat("SIGNATURE DEFINITION\n")
cat("========================================\n")

cat(
    "Feature IDs:",
    length(unique(sig$feature_id)),
    "\n"
)

print(
    sort(
        unique(sig$feature_id)
    )
)


# ============================================================
# Containers
# ============================================================

all_cell_scores <- list()
all_sample_summaries <- list()
all_coverage <- list()

cell_k <- 1
sample_k <- 1
coverage_k <- 1


# ============================================================
# Process each astrocyte gate
# ============================================================

for (gate in gates) {

    cat("\n\n========================================\n")
    cat("GATE:", gate, "\n")
    cat("========================================\n")


    input_rds <- file.path(
        processed_dir,
        paste0(
            "gse154208_",
            gate,
            ".rds"
        )
    )


    if (!file.exists(input_rds)) {

        stop(
            paste(
                "Missing input:",
                input_rds
            )
        )
    }


    obj <- readRDS(input_rds)

    DefaultAssay(obj) <- "RNA"


    cat(
        "Cells:",
        ncol(obj),
        "\n"
    )

    cat(
        "Genes:",
        nrow(obj),
        "\n"
    )

    cat("\nCells per sample:\n")

    print(
        table(
            obj$sample_id
        )
    )


    # --------------------------------------------------------
    # Build signatures specifically for this dataset
    # --------------------------------------------------------

    feature_ids <- unique(
        sig$feature_id
    )

    signatures <- lapply(
        feature_ids,
        function(feature) {

            genes <- unique(
                sig$gene[
                    sig$feature_id == feature
                ]
            )

            intersect(
                genes,
                rownames(obj[["RNA"]])
            )
        }
    )

    names(signatures) <- feature_ids


    # --------------------------------------------------------
    # Signature coverage
    # --------------------------------------------------------

    for (feature in feature_ids) {

        reference_genes <- unique(
            sig$gene[
                sig$feature_id == feature
            ]
        )

        present_genes <-
            signatures[[feature]]

        coverage_row <- data.frame(

            gate = gate,

            feature_id = feature,

            n_reference =
                length(reference_genes),

            n_present =
                length(present_genes),

            coverage_pct =
                100 *
                length(present_genes) /
                length(reference_genes),

            stringsAsFactors = FALSE
        )

        all_coverage[[coverage_k]] <-
            coverage_row

        coverage_k <- coverage_k + 1
    }


    coverage_df_gate <- do.call(
        rbind,
        all_coverage
    )

    coverage_df_gate <- coverage_df_gate[
        coverage_df_gate$gate == gate,
        ,
        drop = FALSE
    ]


    cat("\nSignature coverage:\n")

    print(
        coverage_df_gate,
        row.names = FALSE,
        digits = 4
    )


    empty_signatures <- names(
        signatures[
            lengths(signatures) == 0
        ]
    )

    if (length(empty_signatures) > 0) {

        stop(
            paste(
                "Empty signatures:",
                paste(
                    empty_signatures,
                    collapse = ", "
                )
            )
        )
    }


    # --------------------------------------------------------
    # UCell
    #
    # Same representation principle as GSE186003:
    # RNA assay + raw counts.
    # --------------------------------------------------------

    cat("\nRunning UCell...\n")

    obj <- AddModuleScore_UCell(
        obj,
        features = signatures,
        assay = "RNA",
        slot = "counts",
        name = "_UCell"
    )


    # --------------------------------------------------------
    # Identify generated columns
    # --------------------------------------------------------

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

    print(
        ucell_columns
    )


    # --------------------------------------------------------
    # Cell-level export
    # --------------------------------------------------------

    meta <- obj@meta.data


    cell_scores <- data.frame(

        cell =
            rownames(meta),

        gate =
            gate,

        sample_id =
            as.character(meta$sample_id),

        condition =
            as.character(meta$condition),

        meta[
            ,
            ucell_columns,
            drop = FALSE
        ],

        check.names = FALSE
    )


    all_cell_scores[[cell_k]] <-
        cell_scores

    cell_k <- cell_k + 1


    # --------------------------------------------------------
    # Sample-level summaries
    #
    # Biological unit = mouse/sample.
    # Cells are NOT treated as biological replicates.
    # --------------------------------------------------------

    for (sample_id in sort(unique(meta$sample_id))) {

        idx <- meta$sample_id == sample_id

        condition <- unique(
            as.character(
                meta$condition[idx]
            )
        )


        for (column in ucell_columns) {

            values <- meta[
                idx,
                column
            ]


            pathway <- sub(
                "_UCell$",
                "",
                column
            )


            row <- data.frame(

                gate =
                    gate,

                sample_id =
                    sample_id,

                condition =
                    condition,

                pathway =
                    pathway,

                n_cells =
                    sum(idx),

                mean_score =
                    mean(
                        values,
                        na.rm = TRUE
                    ),

                median_score =
                    median(
                        values,
                        na.rm = TRUE
                    ),

                sd_score =
                    sd(
                        values,
                        na.rm = TRUE
                    ),

                q25 =
                    quantile(
                        values,
                        0.25,
                        na.rm = TRUE
                    ),

                q75 =
                    quantile(
                        values,
                        0.75,
                        na.rm = TRUE
                    ),

                stringsAsFactors = FALSE
            )


            all_sample_summaries[[sample_k]] <-
                row

            sample_k <- sample_k + 1
        }
    }


    # --------------------------------------------------------
    # Save scored object
    # --------------------------------------------------------

    output_rds <- file.path(
        processed_dir,
        paste0(
            "gse154208_",
            gate,
            "_ucell.rds"
        )
    )

    saveRDS(
        obj,
        output_rds
    )

    cat(
        "Saved scored object:",
        output_rds,
        "\n"
    )


    rm(obj)

    gc()
}


# ============================================================
# Combine outputs
# ============================================================

cell_scores_all <- do.call(
    rbind,
    all_cell_scores
)

sample_summary_all <- do.call(
    rbind,
    all_sample_summaries
)

coverage_all <- do.call(
    rbind,
    all_coverage
)


# ============================================================
# Restrict primary comparison table to the six primary pathways
# ============================================================

primary_summary <- sample_summary_all[
    sample_summary_all$pathway %in%
        primary_pathways,
    ,
    drop = FALSE
]


# ============================================================
# Exports
# ============================================================

write.table(
    cell_scores_all,
    gzfile(
        file.path(
            processed_dir,
            "gse154208_astro_ucell_cell_scores.tsv.gz"
        )
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


write.table(
    sample_summary_all,
    file.path(
        table_dir,
        "astro_ucell_sample_summary_all.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


write.table(
    primary_summary,
    file.path(
        table_dir,
        "astro_ucell_sample_summary_primary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


write.table(
    coverage_all,
    file.path(
        table_dir,
        "astro_ucell_signature_coverage.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# Console report — balanced gate
# ============================================================

balanced <- primary_summary[
    primary_summary$gate ==
        "astro_balanced",
    ,
    drop = FALSE
]


cat("\n\n========================================\n")
cat("PRIMARY ANALYSIS — ASTRO BALANCED\n")
cat("========================================\n")


for (pathway in primary_pathways) {

    cat(
        "\n",
        pathway,
        "\n",
        sep = ""
    )

    z <- balanced[
        balanced$pathway == pathway,
        c(
            "sample_id",
            "condition",
            "n_cells",
            "mean_score",
            "median_score"
        ),
        drop = FALSE
    ]

    print(
        z,
        row.names = FALSE,
        digits = 5
    )
}


cat("\n========================================\n")
cat("OUTPUTS\n")
cat("========================================\n")

cat(
    "Cell scores:",
    file.path(
        processed_dir,
        "gse154208_astro_ucell_cell_scores.tsv.gz"
    ),
    "\n"
)

cat(
    "Sample summary:",
    file.path(
        table_dir,
        "astro_ucell_sample_summary_primary.tsv"
    ),
    "\n"
)

cat(
    "Coverage:",
    file.path(
        table_dir,
        "astro_ucell_signature_coverage.tsv"
    ),
    "\n"
)

cat("\nDone.\n")

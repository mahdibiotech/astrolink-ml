#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(dplyr)
})

input_rds <-
    "data/processed/GSE154208/gse154208_reference_12k.rds"

output_file <-
    "results/tables/GSE154208/reference12k_annotation_validation.tsv"

obj <- readRDS(input_rds)

DefaultAssay(obj) <- "RNA"


markers <- c(

    # Astrocytes
    "Aqp4",
    "Aldoc",
    "Slc1a2",
    "Slc1a3",
    "Glul",
    "Gfap",

    # Pan-neuronal
    "Snap25",
    "Syt1",
    "Rbfox3",

    # Excitatory
    "Slc17a7",
    "Slc17a6",

    # Inhibitory
    "Gad1",
    "Gad2",
    "Slc32a1",

    # Immature neuronal
    "Dcx",
    "Dlx2",
    "Dlx5",

    # Microglia
    "P2ry12",
    "Tmem119",
    "Cx3cr1",
    "Aif1",

    # Macrophage / BAM
    "Pf4",
    "Ms4a7",
    "Mgl2",
    "F13a1",

    # Endothelial
    "Pecam1",
    "Cldn5",
    "Kdr",
    "Rbp7",

    # Oligodendrocyte
    "Mbp",
    "Plp1",
    "Mog",

    # OPC
    "Pdgfra",
    "Cspg4",

    # Ependymal
    "Foxj1",
    "Pifo",

    # T cells
    "Cd3e",
    "Trac",

    # Neutrophils
    "Ly6g",
    "S100a8",
    "S100a9"
)


markers <- intersect(
    markers,
    rownames(obj)
)


# ============================================================
# Retrieve normalized expression
# ============================================================

expr <- FetchData(
    obj,
    vars = markers,
    layer = "data"
)

expr$cluster <- as.character(
    Idents(obj)
)


# ============================================================
# Summaries
# ============================================================

rows <- list()

k <- 1


for (cl in sort(unique(expr$cluster))) {

    x <- expr[
        expr$cluster == cl,
        markers,
        drop = FALSE
    ]

    for (gene in markers) {

        values <- x[[gene]]

        rows[[k]] <- data.frame(

            cluster = cl,

            gene = gene,

            mean_expression =
                mean(values),

            median_expression =
                median(values),

            pct_detected =
                100 * mean(values > 0),

            stringsAsFactors = FALSE
        )

        k <- k + 1
    }
}


result <- do.call(
    rbind,
    rows
)


write.table(
    result,
    output_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


cat("\n========================================\n")
cat("ANNOTATION VALIDATION\n")
cat("========================================\n")


for (cl in sort(unique(result$cluster))) {

    cat(
        "\nCLUSTER",
        cl,
        "\n"
    )

    z <- result[
        result$cluster == cl,
    ]

    z <- z[
        order(
            -z$mean_expression
        ),
    ]

    print(
        head(
            z[
                ,
                c(
                    "gene",
                    "mean_expression",
                    "pct_detected"
                )
            ],
            12
        ),
        row.names = FALSE
    )
}


cat(
    "\nSaved:",
    output_file,
    "\n"
)

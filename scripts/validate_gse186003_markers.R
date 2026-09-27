suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
})

input_file <- "data/processed/GSE186003/astrolink_subset.rds"

figure_dir <- "results/figures/GSE186003"
table_dir  <- "results/tables/GSE186003"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading AstroLink subset...\n")

obj <- readRDS(input_file)

DefaultAssay(obj) <- "RNA"

cat(
    "Object:",
    nrow(obj), "genes x",
    ncol(obj), "cells\n"
)

# --------------------------------------------------
# Marker/signature genes
# --------------------------------------------------

marker_groups <- list(

    Astrocyte = c(
        "Aqp4",
        "Aldoc",
        "Slc1a2",
        "Slc1a3",
        "Glul",
        "Gfap"
    ),

    GABAergic = c(
        "Gad1",
        "Gad2",
        "Slc32a1"
    ),

    Glutamatergic = c(
        "Slc17a6",
        "Slc17a7"
    ),

    Lactate = c(
        "Slc16a1",
        "Slc16a3",
        "Slc16a7",
        "Ldha",
        "Ldhb"
    ),

    Glucose = c(
        "Slc2a1",
        "Slc2a3"
    ),

    Glutamate_Glutamine = c(
        "Slc1a2",
        "Slc1a3",
        "Glul",
        "Gls"
    ),

    Glycolysis = c(
        "Hk1",
        "Hk2",
        "Pfkm",
        "Pkm"
    ),

    TCA = c(
        "Cs",
        "Idh3a",
        "Ogdh",
        "Sdha"
    )
)

requested_genes <- unique(unlist(marker_groups))

present_genes <- requested_genes[
    requested_genes %in% rownames(obj)
]

missing_genes <- setdiff(
    requested_genes,
    present_genes
)

cat("\nPresent genes:\n")
print(present_genes)

cat("\nMissing genes:\n")
print(missing_genes)

write.table(
    data.frame(gene = present_genes),
    file = file.path(table_dir, "present_marker_genes.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    data.frame(gene = missing_genes),
    file = file.path(table_dir, "missing_marker_genes.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# --------------------------------------------------
# DotPlot by cell class
# --------------------------------------------------

p1 <- DotPlot(
    obj,
    features = present_genes,
    group.by = "cell_class"
) +
    RotatedAxis() +
    ggtitle(
        "AstroLink-ML — lineage and metabolic markers"
    )

ggsave(
    file.path(
        figure_dir,
        "marker_dotplot_cell_class.pdf"
    ),
    p1,
    width = 15,
    height = 6
)

# --------------------------------------------------
# DotPlot by age + cell class
# --------------------------------------------------

obj$age_cell_class <- paste(
    obj$age,
    obj$cell_class,
    sep = "_"
)

p2 <- DotPlot(
    obj,
    features = present_genes,
    group.by = "age_cell_class"
) +
    RotatedAxis() +
    ggtitle(
        "AstroLink-ML — markers across developmental age"
    )

ggsave(
    file.path(
        figure_dir,
        "marker_dotplot_age_cellclass.pdf"
    ),
    p2,
    width = 15,
    height = 9
)

# --------------------------------------------------
# Average expression table
# --------------------------------------------------

avg <- AggregateExpression(
    obj,
    assays = "RNA",
    features = present_genes,
    group.by = c(
        "age",
        "cell_class"
    ),
    return.seurat = FALSE
)

avg_matrix <- avg$RNA

write.table(
    avg_matrix,
    file = file.path(
        table_dir,
        "marker_average_expression.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

cat("\nGenerated files:\n")

cat(
    "- marker_dotplot_cell_class.pdf\n",
    "- marker_dotplot_age_cellclass.pdf\n",
    "- marker_average_expression.tsv\n"
)

cat("\nMarker validation completed.\n")

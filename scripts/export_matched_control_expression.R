#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
})

input_rds <-
    "data/processed/GSE186003/astrolink_subset_v3_ucell.rds"

neighbor_file <-
    "results/tables/GSE186003/matched_control_neighbors.tsv"

output_file <-
    "data/processed/GSE186003/matched_control_expression.tsv.gz"


obj <- readRDS(input_rds)

DefaultAssay(obj) <- "RNA"

neighbors <- read.delim(
    neighbor_file,
    stringsAsFactors = FALSE
)

genes <- unique(
    neighbors$gene
)

expr <- LayerData(
    obj,
    assay = "RNA",
    layer = "data"
)

genes_present <- intersect(
    genes,
    rownames(expr)
)

missing <- setdiff(
    genes,
    rownames(expr)
)

cat("\n========================================\n")
cat("MATCHED CONTROL EXPRESSION EXPORT\n")
cat("========================================\n")

cat("Requested genes:", length(genes), "\n")
cat("Present genes  :", length(genes_present), "\n")
cat("Missing genes  :", length(missing), "\n")
cat("Cells          :", ncol(expr), "\n")


expr_sub <- expr[
    genes_present,
    ,
    drop = FALSE
]


meta <- obj@meta.data

if (!identical(
    colnames(expr_sub),
    rownames(meta)
)) {
    stop("Expression/metadata alignment failed.")
}


out <- data.frame(
    cell_id = colnames(expr_sub),
    orig.ident = meta$orig.ident,
    age = meta$age,
    cell_class = meta$cell_class,
    t(as.matrix(expr_sub)),
    check.names = FALSE,
    stringsAsFactors = FALSE
)


gz <- gzfile(
    output_file,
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


cat("\nSaved:", output_file, "\n")
cat("Dimensions:", nrow(out), "x", ncol(out), "\n")
cat("\nDone.\n")

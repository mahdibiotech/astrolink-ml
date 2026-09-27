#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(dplyr)
    library(ggplot2)
})

input_rds <-
    "data/processed/GSE154208/gse154208_reference_12k.rds"

output_dir <-
    "results/tables/GSE154208"

figure_dir <-
    "results/figures/GSE154208"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(input_rds)

DefaultAssay(obj) <- "RNA"

# ------------------------------------------------------------
# Marker panel
# ------------------------------------------------------------

marker_panel <- list(

    Astrocyte = c(
        "Aqp4",
        "Aldoc",
        "Slc1a2",
        "Slc1a3",
        "Glul",
        "Gfap"
    ),

    Neuronal = c(
        "Snap25",
        "Syt1",
        "Rbfox3"
    ),

    Excitatory = c(
        "Slc17a7",
        "Slc17a6"
    ),

    Inhibitory = c(
        "Gad1",
        "Gad2",
        "Slc32a1"
    ),

    Oligodendrocyte = c(
        "Mbp",
        "Plp1",
        "Mog",
        "Cnp"
    ),

    OPC = c(
        "Pdgfra",
        "Cspg4",
        "Olig1",
        "Olig2"
    ),

    Microglia = c(
        "P2ry12",
        "Cx3cr1",
        "Aif1",
        "Tmem119"
    ),

    Endothelial = c(
        "Pecam1",
        "Cldn5",
        "Kdr",
        "Rbp7"
    ),

    Pericyte = c(
        "Pdgfrb",
        "Rgs5",
        "Cspg4"
    ),

    Ependymal = c(
        "Foxj1",
        "Pifo",
        "Tppp3"
    )
)

all_markers <- unique(
    unlist(marker_panel)
)

present_markers <- intersect(
    all_markers,
    rownames(obj)
)

missing_markers <- setdiff(
    all_markers,
    rownames(obj)
)

cat("\nPresent markers:\n")
print(present_markers)

cat("\nMissing markers:\n")
print(missing_markers)

write.table(
    data.frame(
        marker = present_markers
    ),
    file.path(
        output_dir,
        "reference12k_present_annotation_markers.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    data.frame(
        marker = missing_markers
    ),
    file.path(
        output_dir,
        "reference12k_missing_annotation_markers.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ------------------------------------------------------------
# Cluster markers
# ------------------------------------------------------------

cat("\nFinding cluster markers...\n")

cluster_markers <- FindAllMarkers(
    obj,
    assay = "RNA",
    only.pos = TRUE,
    min.pct = 0.20,
    logfc.threshold = 0.25,
    test.use = "wilcox",
    verbose = FALSE
)

write.table(
    cluster_markers,
    file.path(
        output_dir,
        "reference12k_all_cluster_markers.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ------------------------------------------------------------
# Top 10 genes per cluster
# ------------------------------------------------------------

fc_col <- if ("avg_log2FC" %in% colnames(cluster_markers)) {
    "avg_log2FC"
} else {
    "avg_logFC"
}

top10 <- cluster_markers %>%
    group_by(cluster) %>%
    arrange(
        desc(.data[[fc_col]]),
        .by_group = TRUE
    ) %>%
    slice_head(n = 10) %>%
    ungroup()

write.table(
    top10,
    file.path(
        output_dir,
        "reference12k_top10_cluster_markers.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ------------------------------------------------------------
# DotPlot marker panel
# ------------------------------------------------------------

p_dot <- DotPlot(
    obj,
    features = marker_panel,
    assay = "RNA",
    cols = c("lightgrey", "blue")
) +
    RotatedAxis() +
    ggtitle(
        "GSE154208 reference — cell-type marker panel"
    )

ggsave(
    file.path(
        figure_dir,
        "reference12k_celltype_marker_dotplot.png"
    ),
    p_dot,
    width = 14,
    height = 8,
    dpi = 300
)

ggsave(
    file.path(
        figure_dir,
        "reference12k_celltype_marker_dotplot.pdf"
    ),
    p_dot,
    width = 14,
    height = 8
)

cat("\n========================================\n")
cat("TOP MARKERS BY CLUSTER\n")
cat("========================================\n\n")

print(
    top10 %>%
        select(
            cluster,
            gene,
            all_of(fc_col),
            pct.1,
            pct.2,
            p_val_adj
        ),
    n = Inf
)

cat("\nSaved marker tables and DotPlot.\n")

#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
})

set.seed(42)

# ============================================================
# AstroLink-ML
# GSE154208 memory-efficient reference preprocessing
#
# Full filtered dataset:
#   41,679 cells retained for downstream biological analyses.
#
# Reference embedding:
#   max 3,000 cells/sample
#   balanced across biological samples.
#
# The downsampling is used ONLY for dimensionality reduction,
# clustering and cell-type annotation.
# ============================================================


input_rds <-
    "data/processed/GSE154208/gse154208_filtered.rds"

output_rds <-
    "data/processed/GSE154208/gse154208_reference_12k.rds"

table_dir <-
    "results/tables/GSE154208"

figure_dir <-
    "results/figures/GSE154208"

dir.create(
    table_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

dir.create(
    figure_dir,
    recursive = TRUE,
    showWarnings = FALSE
)


# ============================================================
# Load filtered object
# ============================================================

obj <- readRDS(input_rds)

DefaultAssay(obj) <- "RNA"

cat("\n========================================\n")
cat("FULL FILTERED DATASET\n")
cat("========================================\n")

cat(
    "Genes:",
    nrow(obj),
    "\n"
)

cat(
    "Cells:",
    ncol(obj),
    "\n"
)

cat("\nCells per sample:\n")

print(
    table(obj$sample_id)
)


# ============================================================
# Balanced sample-level downsampling
# ============================================================

sample_ids <- sort(
    unique(obj$sample_id)
)

selected_cells <- character()


for (sample_id in sample_ids) {

    sample_cells <- colnames(obj)[
        obj$sample_id == sample_id
    ]

    n_select <- min(
        3000,
        length(sample_cells)
    )

    chosen <- sample(
        sample_cells,
        size = n_select,
        replace = FALSE
    )

    selected_cells <- c(
        selected_cells,
        chosen
    )

    cat(
        "Sample",
        sample_id,
        ":",
        length(sample_cells),
        "->",
        n_select,
        "cells\n"
    )
}


ref <- subset(
    obj,
    cells = selected_cells
)


# Remove original large object from memory immediately.
rm(obj)

gc()


cat("\n========================================\n")
cat("REFERENCE SUBSET\n")
cat("========================================\n")

cat(
    "Cells:",
    ncol(ref),
    "\n"
)

cat("\nCells per sample:\n")

print(
    table(ref$sample_id)
)

cat("\nCells per condition:\n")

print(
    table(ref$condition)
)


# ============================================================
# Join layers
# ============================================================

if (length(Layers(ref[["RNA"]])) > 1) {

    ref[["RNA"]] <- JoinLayers(
        ref[["RNA"]]
    )
}

cat("\nRNA layers:\n")

print(
    Layers(ref[["RNA"]])
)


# ============================================================
# Normalization
# ============================================================

ref <- NormalizeData(
    ref,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
)

gc()


# ============================================================
# Highly variable genes
# ============================================================

ref <- FindVariableFeatures(
    ref,
    selection.method = "vst",
    nfeatures = 1500,
    verbose = FALSE
)

hvg <- VariableFeatures(ref)

cat(
    "\nVariable features:",
    length(hvg),
    "\n"
)


# ============================================================
# Scale ONLY HVGs
# ============================================================

ref <- ScaleData(
    ref,
    features = hvg,
    verbose = FALSE
)

gc()


# ============================================================
# PCA
# ============================================================

cat("\nRunning PCA...\n")

ref <- RunPCA(
    ref,
    features = hvg,
    npcs = 20,
    verbose = FALSE
)

gc()

cat("PCA complete.\n")


# ============================================================
# Neighbor graph
# ============================================================

cat("Finding neighbors...\n")

ref <- FindNeighbors(
    ref,
    dims = 1:20,
    verbose = FALSE
)


# ============================================================
# Clustering
# ============================================================

cat("Clustering...\n")

ref <- FindClusters(
    ref,
    resolution = 0.4,
    random.seed = 42,
    verbose = FALSE
)


# ============================================================
# UMAP
# ============================================================

cat("Running UMAP...\n")

ref <- RunUMAP(
    ref,
    dims = 1:20,
    seed.use = 42,
    verbose = FALSE
)

cat("UMAP complete.\n")


# ============================================================
# Export reference composition
# ============================================================

composition <- as.data.frame(
    table(
        sample_id = ref$sample_id,
        condition = ref$condition,
        cluster = Idents(ref)
    )
)

composition <- composition[
    composition$Freq > 0,
    ,
    drop = FALSE
]


write.table(
    composition,
    file.path(
        table_dir,
        "reference12k_cluster_composition.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# UMAP — sample
# ============================================================

p_sample <- DimPlot(
    ref,
    reduction = "umap",
    group.by = "sample_id",
    shuffle = TRUE,
    pt.size = 0.25
) +
    ggtitle(
        "GSE154208 reference — biological samples"
    )


ggsave(
    file.path(
        figure_dir,
        "reference12k_umap_by_sample.png"
    ),
    p_sample,
    width = 8,
    height = 6,
    dpi = 250
)


# ============================================================
# UMAP — condition
# ============================================================

p_condition <- DimPlot(
    ref,
    reduction = "umap",
    group.by = "condition",
    shuffle = TRUE,
    pt.size = 0.25
) +
    ggtitle(
        "GSE154208 reference — experimental condition"
    )


ggsave(
    file.path(
        figure_dir,
        "reference12k_umap_by_condition.png"
    ),
    p_condition,
    width = 8,
    height = 6,
    dpi = 250
)


# ============================================================
# UMAP — clusters
# ============================================================

p_cluster <- DimPlot(
    ref,
    reduction = "umap",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.2
) +
    ggtitle(
        "GSE154208 reference — unsupervised clusters"
    )


ggsave(
    file.path(
        figure_dir,
        "reference12k_umap_clusters.png"
    ),
    p_cluster,
    width = 8,
    height = 6,
    dpi = 250
)


# ============================================================
# PCA elbow
# ============================================================

p_elbow <- ElbowPlot(
    ref,
    ndims = 20
)


ggsave(
    file.path(
        figure_dir,
        "reference12k_pca_elbow.png"
    ),
    p_elbow,
    width = 7,
    height = 5,
    dpi = 250
)


# ============================================================
# Save reference object
# ============================================================

saveRDS(
    ref,
    output_rds
)


# ============================================================
# Final report
# ============================================================

cat("\n========================================\n")
cat("REFERENCE DATASET COMPLETE\n")
cat("========================================\n")

cat(
    "Genes:",
    nrow(ref),
    "\n"
)

cat(
    "Cells:",
    ncol(ref),
    "\n"
)

cat(
    "Clusters:",
    length(levels(Idents(ref))),
    "\n"
)

cat(
    "Variable features:",
    length(VariableFeatures(ref)),
    "\n"
)


cat("\nCells per sample:\n")

print(
    table(ref$sample_id)
)


cat("\nCluster sizes:\n")

print(
    sort(
        table(Idents(ref)),
        decreasing = TRUE
    )
)


cat("\nReductions:\n")

print(
    Reductions(ref)
)


cat("\nRNA layers:\n")

print(
    Layers(ref[["RNA"]])
)


cat("\nSaved:\n")

cat(
    output_rds,
    "\n"
)

cat(
    file.path(
        figure_dir,
        "reference12k_umap_clusters.png"
    ),
    "\n"
)

cat("\nDone.\n")

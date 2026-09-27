#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
})

# ============================================================
# AstroLink-ML
# GSE154208 preprocessing
#
# External perturbation dataset:
#   104 / 105 = CNO
#   106 / 107 = Saccharin
#
# QC thresholds were chosen BEFORE clustering after
# sensitivity analysis across lenient/balanced/conservative
# filtering strategies.
# ============================================================

input_rds <-
    "data/processed/GSE154208/gse154208_raw_merged.rds"

output_rds <-
    "data/processed/GSE154208/gse154208_preprocessed.rds"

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


# ------------------------------------------------------------
# Load
# ------------------------------------------------------------

obj <- readRDS(input_rds)

cat("\n========================================\n")
cat("INPUT\n")
cat("========================================\n")

cat("Genes :", nrow(obj), "\n")
cat("Cells :", ncol(obj), "\n")

cat("\nRNA layers before filtering:\n")
print(Layers(obj[["RNA"]]))


# ------------------------------------------------------------
# Balanced QC filter
# ------------------------------------------------------------

keep <- (
    obj$nFeature_RNA >= 300 &
    obj$nFeature_RNA <= 2500 &
    obj$nCount_RNA <= 10000 &
    obj$percent.mt < 15
)

obj <- subset(
    obj,
    cells = colnames(obj)[keep]
)


cat("\n========================================\n")
cat("AFTER QC\n")
cat("========================================\n")

cat("Cells:", ncol(obj), "\n")

cat("\nCells per sample:\n")
print(
    table(obj$sample_id)
)

cat("\nCells per condition:\n")
print(
    table(obj$condition)
)


# ------------------------------------------------------------
# Join raw-count layers
#
# Seurat v5 merge may preserve one counts layer per sample.
# We join them before standard RNA normalization.
# ------------------------------------------------------------

obj[["RNA"]] <- JoinLayers(
    obj[["RNA"]]
)

cat("\nRNA layers after JoinLayers:\n")
print(
    Layers(obj[["RNA"]])
)


# ------------------------------------------------------------
# Standard log normalization
# ------------------------------------------------------------

DefaultAssay(obj) <- "RNA"

obj <- NormalizeData(
    obj,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
)

obj <- FindVariableFeatures(
    obj,
    selection.method = "vst",
    nfeatures = 3000,
    verbose = FALSE
)

cat(
    "\nVariable features:",
    length(
        VariableFeatures(obj)
    ),
    "\n"
)


# ------------------------------------------------------------
# Scale + PCA
# ------------------------------------------------------------

obj <- ScaleData(
    obj,
    features = VariableFeatures(obj),
    verbose = FALSE
)

obj <- RunPCA(
    obj,
    features = VariableFeatures(obj),
    npcs = 50,
    verbose = FALSE
)


# ------------------------------------------------------------
# Neighbor graph / clustering / UMAP
#
# 30 PCs is a prespecified working choice.
# We retain 50 PCs so dimensionality can be revisited later.
# ------------------------------------------------------------

obj <- FindNeighbors(
    obj,
    dims = 1:30,
    verbose = FALSE
)

obj <- FindClusters(
    obj,
    resolution = 0.5,
    random.seed = 42,
    verbose = FALSE
)

obj <- RunUMAP(
    obj,
    dims = 1:30,
    seed.use = 42,
    verbose = FALSE
)


# ------------------------------------------------------------
# QC summary after filtering
# ------------------------------------------------------------

meta <- obj@meta.data

summary_rows <- list()

samples <- sort(
    unique(meta$sample_id)
)


for (sample_id in samples) {

    x <- meta[
        meta$sample_id == sample_id,
        ,
        drop = FALSE
    ]

    summary_rows[[sample_id]] <- data.frame(

        sample_id =
            sample_id,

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
}


qc_after <- do.call(
    rbind,
    summary_rows
)


write.table(
    qc_after,
    file.path(
        table_dir,
        "postfilter_qc_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ------------------------------------------------------------
# Cluster counts
# ------------------------------------------------------------

cluster_counts <- as.data.frame(
    table(
        sample_id = obj$sample_id,
        condition = obj$condition,
        cluster = Idents(obj)
    )
)

cluster_counts <- cluster_counts[
    cluster_counts$Freq > 0,
]


write.table(
    cluster_counts,
    file.path(
        table_dir,
        "cluster_counts_by_sample.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ------------------------------------------------------------
# Figures
# ------------------------------------------------------------

p_sample <- DimPlot(
    obj,
    reduction = "umap",
    group.by = "sample_id",
    pt.size = 0.15
) +
    ggtitle(
        "GSE154208 — UMAP by biological sample"
    )


ggsave(
    file.path(
        figure_dir,
        "umap_by_sample.png"
    ),
    p_sample,
    width = 8,
    height = 6,
    dpi = 300
)


p_condition <- DimPlot(
    obj,
    reduction = "umap",
    group.by = "condition",
    pt.size = 0.15
) +
    ggtitle(
        "GSE154208 — UMAP by experimental condition"
    )


ggsave(
    file.path(
        figure_dir,
        "umap_by_condition.png"
    ),
    p_condition,
    width = 8,
    height = 6,
    dpi = 300
)


p_cluster <- DimPlot(
    obj,
    reduction = "umap",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.15
) +
    ggtitle(
        "GSE154208 — unsupervised clusters"
    )


ggsave(
    file.path(
        figure_dir,
        "umap_clusters.png"
    ),
    p_cluster,
    width = 8,
    height = 6,
    dpi = 300
)


p_elbow <- ElbowPlot(
    obj,
    ndims = 50
)


ggsave(
    file.path(
        figure_dir,
        "pca_elbow.png"
    ),
    p_elbow,
    width = 7,
    height = 5,
    dpi = 300
)


# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

saveRDS(
    obj,
    output_rds
)


# ------------------------------------------------------------
# Final report
# ------------------------------------------------------------

cat("\n========================================\n")
cat("FINAL OBJECT\n")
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

cat(
    "Clusters:",
    length(levels(Idents(obj))),
    "\n"
)

cat(
    "Variable features:",
    length(VariableFeatures(obj)),
    "\n"
)

cat("\nCells per sample:\n")

print(
    table(
        obj$sample_id
    )
)

cat("\nCluster sizes:\n")

print(
    sort(
        table(Idents(obj)),
        decreasing = TRUE
    )
)

cat("\nRNA layers:\n")
print(
    Layers(obj[["RNA"]])
)

cat("\nReductions:\n")
print(
    Reductions(obj)
)

cat("\nSaved:")
cat("\n", output_rds)
cat("\n", file.path(
    figure_dir,
    "umap_by_sample.png"
))
cat("\n", file.path(
    figure_dir,
    "umap_by_condition.png"
))
cat("\n", file.path(
    figure_dir,
    "umap_clusters.png"
))
cat("\n")

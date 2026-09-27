#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
})

input_rds <-
    "data/processed/GSE154208/gse154208_raw_merged.rds"

filtered_rds <-
    "data/processed/GSE154208/gse154208_filtered.rds"

output_rds <-
    "data/processed/GSE154208/gse154208_preprocessed_light.rds"

table_dir <-
    "results/tables/GSE154208"

figure_dir <-
    "results/figures/GSE154208"

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(input_rds)

cat("\nINPUT CELLS:", ncol(obj), "\n")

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

cat("AFTER QC:", ncol(obj), "\n")

obj[["RNA"]] <- JoinLayers(
    obj[["RNA"]]
)

DefaultAssay(obj) <- "RNA"

saveRDS(
    obj,
    filtered_rds
)

cat("Checkpoint saved:", filtered_rds, "\n")

gc()

obj <- NormalizeData(
    obj,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
)

obj <- FindVariableFeatures(
    obj,
    selection.method = "vst",
    nfeatures = 1500,
    verbose = FALSE
)

features <- VariableFeatures(obj)

cat(
    "Variable features:",
    length(features),
    "\n"
)

obj <- ScaleData(
    obj,
    features = features,
    verbose = FALSE
)

gc()

obj <- RunPCA(
    obj,
    features = features,
    npcs = 30,
    verbose = FALSE
)

gc()

obj <- FindNeighbors(
    obj,
    dims = 1:20,
    verbose = FALSE
)

obj <- FindClusters(
    obj,
    resolution = 0.4,
    random.seed = 42,
    verbose = FALSE
)

obj <- RunUMAP(
    obj,
    dims = 1:20,
    seed.use = 42,
    verbose = FALSE
)

meta <- obj@meta.data

qc_after <- data.frame(
    sample_id = sort(unique(meta$sample_id)),
    stringsAsFactors = FALSE
)

qc_after$n_cells <- sapply(
    qc_after$sample_id,
    function(s) {
        sum(meta$sample_id == s)
    }
)

qc_after$condition <- sapply(
    qc_after$sample_id,
    function(s) {
        unique(meta$condition[meta$sample_id == s])
    }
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

p1 <- DimPlot(
    obj,
    reduction = "umap",
    group.by = "sample_id",
    pt.size = 0.1
) +
    ggtitle("GSE154208 — UMAP by sample")

ggsave(
    file.path(
        figure_dir,
        "umap_by_sample.png"
    ),
    p1,
    width = 8,
    height = 6,
    dpi = 250
)

p2 <- DimPlot(
    obj,
    reduction = "umap",
    group.by = "condition",
    pt.size = 0.1
) +
    ggtitle("GSE154208 — UMAP by condition")

ggsave(
    file.path(
        figure_dir,
        "umap_by_condition.png"
    ),
    p2,
    width = 8,
    height = 6,
    dpi = 250
)

p3 <- DimPlot(
    obj,
    reduction = "umap",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.1
) +
    ggtitle("GSE154208 — clusters")

ggsave(
    file.path(
        figure_dir,
        "umap_clusters.png"
    ),
    p3,
    width = 8,
    height = 6,
    dpi = 250
)

saveRDS(
    obj,
    output_rds
)

cat("\nFINAL\n")
cat("Cells:", ncol(obj), "\n")
cat("Genes:", nrow(obj), "\n")
cat("Clusters:", length(levels(Idents(obj))), "\n")

cat("\nCluster sizes:\n")
print(
    sort(
        table(Idents(obj)),
        decreasing = TRUE
    )
)

cat("\nSaved:", output_rds, "\n")

suppressPackageStartupMessages({
    library(Seurat)
})

input_file <- "data/raw/GSE186003/GSE186003_P2_P12_P22_dSVZ_Seq.rds"

output_dir <- "data/processed/GSE186003"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading GSE186003...\n")

obj <- readRDS(input_file)

cat(
    "Original object:",
    nrow(obj), "genes x",
    ncol(obj), "cells\n"
)

# --------------------------------------------------
# Populations relevant to AstroLink-ML
# --------------------------------------------------

target_clusters <- c(
    "P2_Astrocytes",
    "P2_GABAergic lineage",
    "P2_GLUergic lineage",

    "P12_Astrocytes",
    "P12_GABAergic lineage",
    "P12_GLUergic lineage",

    "P22_Astrocytes",
    "P22_GABAergic lineage",
    "P22_GLUergic lineage"
)

keep <- obj$Full_clusters %in% target_clusters

astro <- subset(
    obj,
    cells = colnames(obj)[keep]
)

cat(
    "AstroLink subset:",
    nrow(astro), "genes x",
    ncol(astro), "cells\n"
)

# --------------------------------------------------
# Create clean metadata
# --------------------------------------------------

astro$age <- sub(
    "_.*",
    "",
    astro$Full_clusters
)

astro$cell_class <- ifelse(
    grepl("Astrocytes", astro$Full_clusters),
    "Astrocyte",
    ifelse(
        grepl("GABAergic", astro$Full_clusters),
        "GABAergic_lineage",
        "GLUergic_lineage"
    )
)

astro$age <- factor(
    astro$age,
    levels = c("P2", "P12", "P22")
)

astro$cell_class <- factor(
    astro$cell_class,
    levels = c(
        "Astrocyte",
        "GABAergic_lineage",
        "GLUergic_lineage"
    )
)

cat("\nCell counts:\n")

print(
    table(
        astro$age,
        astro$cell_class
    )
)

cat("\nOriginal sample IDs:\n")

print(
    table(
        astro$age,
        astro$orig.ident
    )
)

# --------------------------------------------------
# Save metadata
# --------------------------------------------------

metadata <- astro@meta.data

write.table(
    metadata,
    file = file.path(
        output_dir,
        "astrolink_metadata.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

# --------------------------------------------------
# Save subset
# --------------------------------------------------

saveRDS(
    astro,
    file = file.path(
        output_dir,
        "astrolink_subset.rds"
    ),
    compress = FALSE
)

cat("\nSaved successfully.\n")

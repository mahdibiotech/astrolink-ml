suppressPackageStartupMessages({
    library(Seurat)
})

input_file <- "data/processed/GSE186003/astrolink_subset.rds"

output_dir <- "data/processed/GSE186003"
table_dir  <- "results/tables/GSE186003"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading AstroLink subset...\n")

obj <- readRDS(input_file)

DefaultAssay(obj) <- "RNA"

cat(
    "Object:",
    nrow(obj), "genes x",
    ncol(obj), "cells\n\n"
)

# ============================================================
# 1. Metabolic gene signatures
# ============================================================

signatures <- list(

    glycolysis = c(
        "Hk1",
        "Hk2",
        "Pfkm",
        "Pkm",
        "Ldha",
        "Ldhb"
    ),

    glucose_transport = c(
        "Slc2a1",
        "Slc2a3"
    ),

    lactate_transport = c(
        "Slc16a1",
        "Slc16a3",
        "Slc16a7"
    ),

    astro_glutamate_uptake = c(
        "Slc1a2",
        "Slc1a3"
    ),

    glutamine_synthesis = c(
        "Glul"
    ),

    neuronal_glutamine_use = c(
        "Gls"
    ),

    tca_cycle = c(
        "Cs",
        "Idh3a",
        "Ogdh",
        "Sdha"
    )
)

# ============================================================
# 2. Check genes
# ============================================================

cat("Checking metabolic signatures...\n\n")

for (signature_name in names(signatures)) {

    genes <- signatures[[signature_name]]

    present <- genes[genes %in% rownames(obj)]
    missing <- setdiff(genes, present)

    cat(signature_name, "\n")
    cat("  Present:", paste(present, collapse = ", "), "\n")

    if (length(missing) > 0) {
        cat("  Missing:", paste(missing, collapse = ", "), "\n")
    }

    signatures[[signature_name]] <- present
}

# ============================================================
# 3. Add module scores
# ============================================================

set.seed(42)

for (signature_name in names(signatures)) {

    genes <- signatures[[signature_name]]

    if (length(genes) == 0) {
        next
    }

    obj <- AddModuleScore(
        object = obj,
        features = list(genes),
        name = paste0(signature_name, "_"),
        assay = "RNA",
        seed = 42
    )

    generated_column <- paste0(signature_name, "_1")

    final_column <- paste0(
        signature_name,
        "_score"
    )

    obj[[final_column]] <- obj[[generated_column]]

    obj[[generated_column]] <- NULL
}

# ============================================================
# 4. Biological composite scores
# ============================================================

obj$astro_support_score <-
    obj$astro_glutamate_uptake_score +
    obj$glutamine_synthesis_score +
    obj$glucose_transport_score

obj$neuronal_energy_score <-
    obj$glycolysis_score +
    obj$tca_cycle_score +
    obj$neuronal_glutamine_use_score

# ============================================================
# 5. Export per-cell scores
# ============================================================

score_columns <- c(
    "orig.ident",
    "age",
    "cell_class",
    "glycolysis_score",
    "glucose_transport_score",
    "lactate_transport_score",
    "astro_glutamate_uptake_score",
    "glutamine_synthesis_score",
    "neuronal_glutamine_use_score",
    "tca_cycle_score",
    "astro_support_score",
    "neuronal_energy_score"
)

scores <- obj@meta.data[, score_columns]

scores$cell_id <- rownames(scores)

scores <- scores[
    ,
    c(
        "cell_id",
        score_columns
    )
]

write.table(
    scores,
    file = file.path(
        output_dir,
        "cell_metabolic_scores.tsv"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# ============================================================
# 6. Summary by age and cell type
# ============================================================

numeric_columns <- grep(
    "_score$",
    colnames(scores),
    value = TRUE
)

summary_table <- aggregate(
    scores[, numeric_columns],
    by = list(
        age = scores$age,
        cell_class = scores$cell_class
    ),
    FUN = mean
)

write.table(
    summary_table,
    file = file.path(
        table_dir,
        "metabolic_scores_by_age_cellclass.tsv"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

cat("\nMean metabolic scores:\n\n")
print(summary_table)

# ============================================================
# 7. Save scored Seurat object
# ============================================================

saveRDS(
    obj,
    file = file.path(
        output_dir,
        "astrolink_subset_scored.rds"
    ),
    compress = FALSE
)

cat("\nFiles generated:\n")
cat("- cell_metabolic_scores.tsv\n")
cat("- metabolic_scores_by_age_cellclass.tsv\n")
cat("- astrolink_subset_scored.rds\n")

cat("\nPathway scoring completed successfully.\n")

#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(tidyr)
})

# ============================================================
# AstroLink-ML
# GSE186003 — V3 UCell metabolic-state heatmap
# ============================================================

input_file <-
    "results/tables/GSE186003/v3_ucell_scores_by_age_cellclass.tsv"

output_pdf <-
    "results/figures/GSE186003/v3_ucell_pathway_heatmap.pdf"

output_png <-
    "results/figures/GSE186003/v3_ucell_pathway_heatmap.png"


# ------------------------------------------------------------
# Load
# ------------------------------------------------------------

d <- read.delim(
    input_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

cat("\nInput dimensions:", nrow(d), "x", ncol(d), "\n")


# ------------------------------------------------------------
# Keep the six primary V3 pathways
# ------------------------------------------------------------

pathways <- c(
    "glycolysis",
    "tca_cycle",
    "oxidative_phosphorylation",
    "glutamate_glutamine_metabolism",
    "lactate_metabolism",
    "monocarboxylate_transport"
)

median_columns <- paste0(
    pathways,
    "_UCell_median"
)

missing_columns <- setdiff(
    median_columns,
    colnames(d)
)

if (length(missing_columns) > 0) {
    stop(
        "Missing columns: ",
        paste(missing_columns, collapse = ", ")
    )
}


# ------------------------------------------------------------
# Human-readable labels
# ------------------------------------------------------------

pathway_labels <- c(
    glycolysis = "Glycolysis",
    tca_cycle = "TCA cycle",
    oxidative_phosphorylation = "Oxidative phosphorylation",
    glutamate_glutamine_metabolism = "Glutamate–glutamine metabolism",
    lactate_metabolism = "Lactate metabolism",
    monocarboxylate_transport = "Monocarboxylate transport"
)

class_labels <- c(
    Astrocyte = "Astro",
    GABAergic_lineage = "GABA",
    GLUergic_lineage = "GLU"
)


# ------------------------------------------------------------
# Long format
# ------------------------------------------------------------

long <- d %>%
    select(
        age,
        cell_class,
        n_cells,
        all_of(median_columns)
    ) %>%
    pivot_longer(
        cols = all_of(median_columns),
        names_to = "pathway",
        values_to = "median_ucell"
    )

long$pathway <- sub(
    "_UCell_median$",
    "",
    long$pathway
)

long$pathway_label <-
    pathway_labels[long$pathway]

long$class_label <-
    class_labels[long$cell_class]

long$group <- paste(
    long$age,
    long$class_label,
    sep = " | "
)


# ------------------------------------------------------------
# Explicit ordering
# ------------------------------------------------------------

group_order <- c(
    "P2 | Astro",
    "P2 | GABA",
    "P2 | GLU",
    "P12 | Astro",
    "P12 | GABA",
    "P12 | GLU",
    "P22 | Astro",
    "P22 | GABA",
    "P22 | GLU"
)

pathway_order <- rev(
    unname(pathway_labels[pathways])
)

long$group <- factor(
    long$group,
    levels = group_order
)

long$pathway_label <- factor(
    long$pathway_label,
    levels = pathway_order
)


# ------------------------------------------------------------
# QC
# ------------------------------------------------------------

cat("\n========================================\n")
cat("HEATMAP DATA QC\n")
cat("========================================\n\n")

cat("Rows:", nrow(long), "\n")
cat("Expected:", 9 * 6, "\n")
cat("NA scores:", sum(is.na(long$median_ucell)), "\n")
cat(
    "Range:",
    min(long$median_ucell),
    "to",
    max(long$median_ucell),
    "\n"
)

if (nrow(long) != 54) {
    stop("Expected 54 rows for 9 groups x 6 pathways.")
}

if (anyNA(long$median_ucell)) {
    stop("NA values detected in heatmap scores.")
}


# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

p <- ggplot(
    long,
    aes(
        x = group,
        y = pathway_label,
        fill = median_ucell
    )
) +
    geom_tile(
        color = "white",
        linewidth = 0.8
    ) +
    geom_text(
        aes(
            label = sprintf("%.3f", median_ucell)
        ),
        size = 3.2
    ) +
    scale_fill_viridis_c(
        option = "C",
        name = "Median\nUCell"
    ) +
    labs(
        title = "Pathway-level metabolic states across development",
        subtitle = paste(
            "GSE186003 — median UCell scores;",
            "descriptive cell-state comparison"
        ),
        x = NULL,
        y = NULL,
        caption = paste(
            "Astro = Astrocyte;",
            "GABA/GLU = neuronal-lineage states.",
            "Scores reflect transcriptomic pathway activity, not metabolic flux."
        )
    ) +
    theme_minimal(base_size = 12) +
    theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(
            angle = 45,
            hjust = 1
        ),
        axis.text.y = element_text(
            face = "bold"
        ),
        plot.title = element_text(
            face = "bold"
        ),
        legend.position = "right"
    )


# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

dir.create(
    dirname(output_pdf),
    recursive = TRUE,
    showWarnings = FALSE
)

ggsave(
    output_pdf,
    p,
    width = 11,
    height = 6.5
)

ggsave(
    output_png,
    p,
    width = 11,
    height = 6.5,
    dpi = 300
)

cat("\n========================================\n")
cat("OUTPUT FILES\n")
cat("========================================\n\n")

cat(output_pdf, "\n")
cat(output_png, "\n")

cat("\nDone.\n")

#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
})

input_rds <-
    "data/processed/GSE154208/gse154208_reference_12k.rds"

figure_dir <-
    "results/figures/GSE154208"

dir.create(
    figure_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

obj <- readRDS(input_rds)

DefaultAssay(obj) <- "RNA"


# ============================================================
# Annotation marker panel
#
# IMPORTANT:
# Each gene appears only once.
#
# Cspg4 is kept with OPC.
# Pericytes are represented independently by Pdgfrb/Rgs5.
# ============================================================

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
        "Rgs5"
    ),

    Ependymal = c(
        "Foxj1",
        "Pifo",
        "Tppp3"
    )
)


# ============================================================
# Safety check
# ============================================================

genes <- unlist(
    marker_panel,
    use.names = FALSE
)

duplicated_genes <- unique(
    genes[duplicated(genes)]
)

if (length(duplicated_genes) > 0) {

    stop(
        paste(
            "Duplicated marker genes:",
            paste(
                duplicated_genes,
                collapse = ", "
            )
        )
    )
}

missing_genes <- setdiff(
    genes,
    rownames(obj)
)

if (length(missing_genes) > 0) {

    cat(
        "Missing genes:",
        paste(
            missing_genes,
            collapse = ", "
        ),
        "\n"
    )
}


# ============================================================
# DotPlot
# ============================================================

p <- DotPlot(
    obj,
    features = marker_panel,
    assay = "RNA"
) +
    RotatedAxis() +
    ggtitle(
        "GSE154208 reference — canonical cell-type markers"
    ) +
    theme(
        axis.text.x = element_text(
            size = 9
        ),
        axis.text.y = element_text(
            size = 10
        )
    )


ggsave(
    filename = file.path(
        figure_dir,
        "reference12k_celltype_marker_dotplot.png"
    ),
    plot = p,
    width = 15,
    height = 8,
    dpi = 300
)

ggsave(
    filename = file.path(
        figure_dir,
        "reference12k_celltype_marker_dotplot.pdf"
    ),
    plot = p,
    width = 15,
    height = 8
)


cat("\nDotPlot saved successfully.\n")

cat(
    file.path(
        figure_dir,
        "reference12k_celltype_marker_dotplot.png"
    ),
    "\n"
)

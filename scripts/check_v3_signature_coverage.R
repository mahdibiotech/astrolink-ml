suppressPackageStartupMessages({
    library(Seurat)
    library(msigdbr)
    library(dplyr)
})

input_rds <- "data/processed/GSE186003/astrolink_subset.rds"

output_registry <-
    "results/tables/GSE186003/v3_pathway_signature_coverage.tsv"

output_genes <-
    "config/signatures/v3_pathway_genes.tsv"

dir.create(dirname(output_registry), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(output_genes), recursive = TRUE, showWarnings = FALSE)

cat("Loading Seurat object...\n")
obj <- readRDS(input_rds)

rna_genes <- rownames(obj[["RNA"]])

cat("Genes in RNA assay:", length(rna_genes), "\n")

cat("Loading mouse MSigDB...\n")
msig <- msigdbr(
    db_species = "MM",
    species = "Mus musculus"
)

registry <- data.frame(
    feature_id = c(
        "glycolysis",
        "tca_cycle",
        "oxidative_phosphorylation",
        "glutamate_glutamine_metabolism",
        "lactate_metabolism",
        "lactate_transport",
        "monocarboxylate_transport"
    ),

    gs_name = c(
        "HALLMARK_GLYCOLYSIS",
        "REACTOME_CITRIC_ACID_CYCLE_TCA_CYCLE",
        "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
        "REACTOME_GLUTAMATE_AND_GLUTAMINE_METABOLISM",
        "GOBP_LACTATE_METABOLIC_PROCESS",
        "GOBP_LACTATE_TRANSPORT",
        "REACTOME_PROTON_COUPLED_MONOCARBOXYLATE_TRANSPORT"
    ),

    stringsAsFactors = FALSE
)

coverage_results <- list()
gene_results <- list()

for (i in seq_len(nrow(registry))) {

    feature <- registry$feature_id[i]
    setname <- registry$gs_name[i]

    cat("\n----------------------------------------\n")
    cat("Feature:", feature, "\n")
    cat("MSigDB :", setname, "\n")

    genes <- unique(
        msig$gene_symbol[
            msig$gs_name == setname
        ]
    )

    genes <- genes[!is.na(genes)]

    if (length(genes) == 0) {
        warning("Gene set not found: ", setname)
        next
    }

    present <- intersect(genes, rna_genes)
    missing <- setdiff(genes, rna_genes)

    coverage <- length(present) / length(genes)

    cat("Reference genes :", length(genes), "\n")
    cat("Present genes   :", length(present), "\n")
    cat("Missing genes   :", length(missing), "\n")
    cat(
        "Coverage        :",
        sprintf("%.1f%%", 100 * coverage),
        "\n"
    )

    coverage_results[[feature]] <- data.frame(
        feature_id = feature,
        gs_name = setname,
        n_reference = length(genes),
        n_present = length(present),
        n_missing = length(missing),
        coverage = coverage,
        coverage_percent = 100 * coverage,
        stringsAsFactors = FALSE
    )

    gene_results[[feature]] <- data.frame(
        feature_id = feature,
        gs_name = setname,
        gene = genes,
        present_in_dataset = genes %in% rna_genes,
        stringsAsFactors = FALSE
    )
}

coverage_df <- bind_rows(coverage_results)
genes_df <- bind_rows(gene_results)

write.table(
    coverage_df,
    output_registry,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    genes_df,
    output_genes,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("\n========================================\n")
cat("FINAL COVERAGE SUMMARY\n")
cat("========================================\n")

print(
    coverage_df %>%
        select(
            feature_id,
            n_reference,
            n_present,
            n_missing,
            coverage_percent
        )
)

cat("\nSaved:\n")
cat(output_registry, "\n")
cat(output_genes, "\n")

suppressPackageStartupMessages({
    library(msigdbr)
})

cat("msigdbr:", as.character(packageVersion("msigdbr")), "\n\n")

# Native mouse MSigDB database
mm <- msigdbr(
    db_species = "MM",
    species = "Mus musculus"
)

cat("Rows:", nrow(mm), "\n")
cat("Unique gene sets:", length(unique(mm$gs_name)), "\n")
cat("Unique genes:", length(unique(mm$gene_symbol)), "\n\n")

# Search for biologically relevant sets
keywords <- c(
    "GLYCOL",
    "CITRIC",
    "TCA",
    "OXIDATIVE_PHOSPHORYLATION",
    "GLUTAMATE",
    "GLUTAMINE",
    "LACTATE",
    "MONOCARBOXYLATE"
)

hits <- unique(
    mm[
        Reduce(
            `|`,
            lapply(
                keywords,
                function(k)
                    grepl(k, mm$gs_name, ignore.case = TRUE)
            )
        ),
        c(
            "gs_collection",
            "gs_subcollection",
            "gs_name"
        )
    ]
)

hits <- hits[
    order(
        hits$gs_collection,
        hits$gs_subcollection,
        hits$gs_name
    ),
]

write.table(
    hits,
    "results/tables/GSE186003/candidate_mouse_gene_sets.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("Candidate sets:", nrow(hits), "\n\n")

print(
    hits,
    row.names = FALSE
)

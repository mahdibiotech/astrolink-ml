suppressPackageStartupMessages({
  library(Seurat)
})

file <- "data/raw/GSE186003/GSE186003_P2_P12_P22_dSVZ_Seq.rds"

cat("\n========================================\n")
cat(" AstroLink-ML — GSE186003 inspection\n")
cat("========================================\n\n")

cat("[1] Loading Seurat object...\n")
obj <- readRDS(file)

cat("Object loaded successfully.\n\n")

cat("[2] Object class\n")
print(class(obj))

cat("\n[3] Dimensions\n")
cat("Genes/features :", nrow(obj), "\n")
cat("Cells          :", ncol(obj), "\n")

cat("\n[4] Assays\n")
print(Assays(obj))

cat("\nDefault assay:\n")
print(DefaultAssay(obj))

cat("\n[5] Reductions\n")
print(Reductions(obj))

cat("\n[6] Metadata dimensions\n")
cat("Rows    :", nrow(obj@meta.data), "\n")
cat("Columns :", ncol(obj@meta.data), "\n")

cat("\n[7] Metadata column names\n")
print(colnames(obj@meta.data))

cat("\n[8] First metadata rows\n")
print(head(obj@meta.data))

cat("\n[9] Active identities\n")
print(head(Idents(obj)))
cat("\nIdentity counts:\n")
print(table(Idents(obj)))

cat("\n[10] Unique values for candidate metadata columns\n")

candidate_patterns <- c(
  "cell",
  "type",
  "cluster",
  "ident",
  "age",
  "stage",
  "sample",
  "orig",
  "condition",
  "group"
)

metadata <- obj@meta.data

candidate_columns <- unique(unlist(
  lapply(
    candidate_patterns,
    function(pattern) {
      grep(
        pattern,
        colnames(metadata),
        ignore.case = TRUE,
        value = TRUE
      )
    }
  )
))

print(candidate_columns)

for (column in candidate_columns) {

  cat("\n----------------------------------------\n")
  cat("COLUMN:", column, "\n")

  values <- metadata[[column]]

  if (
    is.factor(values) ||
    is.character(values) ||
    length(unique(values)) <= 30
  ) {

    print(table(values, useNA = "ifany"))

  } else {

    cat(
      "Too many unique values:",
      length(unique(values)),
      "\n"
    )

    print(head(unique(values), 20))
  }
}

cat("\n[11] Feature-name examples\n")
print(head(rownames(obj), 30))

cat("\n[12] Object size in memory\n")
print(object.size(obj), units = "GB")

cat("\n========================================\n")
cat(" Inspection completed\n")
cat("========================================\n")

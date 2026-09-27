#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


INPUT = Path(
    "data/processed/GSE186003/"
    "mechanistic_features_v3.tsv"
)

OUTPUT = Path(
    "results/tables/GSE186003/"
    "mechanistic_expression_by_age_cellclass.tsv"
)

OUTPUT.parent.mkdir(
    parents=True,
    exist_ok=True
)


GENES = [
    "Slc1a2",
    "Slc1a3",
    "Glul",
    "Gls",
    "Slc16a1",
    "Slc16a3",
    "Slc16a7",
    "Ldha",
    "Ldhb",
    "Slc2a1",
    "Slc2a3",
]


df = pd.read_csv(
    INPUT,
    sep="\t"
)


rows = []


for (age, cell_class), group in df.groupby(
    ["age", "cell_class"],
    sort=False
):

    for gene in GENES:

        x = group[gene]

        rows.append({

            "age":
                age,

            "cell_class":
                cell_class,

            "gene":
                gene,

            "n_cells":
                len(group),

            "mean_expression":
                x.mean(),

            "median_expression":
                x.median(),

            "detection_pct":
                100 * (x > 0).mean(),
        })


result = pd.DataFrame(
    rows
)


result.to_csv(
    OUTPUT,
    sep="\t",
    index=False
)


print("\n========================================")
print("MECHANISTIC STATE SUMMARY")
print("========================================\n")

print(
    result.to_string(
        index=False
    )
)

print("\nSaved:")
print(OUTPUT)

#!/usr/bin/env python3

from pathlib import Path

import pandas as pd

from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    balanced_accuracy_score,
    f1_score,
    accuracy_score,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


# ============================================================
# AstroLink-ML
# V3 representation benchmark
#
# P2 + P12 -> P22 developmental holdout
#
# Compare:
#   1. pathway-level UCell representation
#   2. mechanistic gene representation
#   3. combined representation
# ============================================================


PATHWAY_FILE = Path(
    "data/processed/GSE186003/"
    "cell_metabolic_scores_v3_ucell.tsv"
)

GENE_FILE = Path(
    "data/processed/GSE186003/"
    "mechanistic_features_v3.tsv"
)

OUTPUT_DIR = Path(
    "results/ml/GSE186003/"
    "v3_representation_benchmark"
)

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)


PATHWAY_FEATURES = [
    "glycolysis_UCell",
    "tca_cycle_UCell",
    "oxidative_phosphorylation_UCell",
    "glutamate_glutamine_metabolism_UCell",
    "lactate_metabolism_UCell",
    "monocarboxylate_transport_UCell",
]


GENE_FEATURES = [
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


# ------------------------------------------------------------
# Load
# ------------------------------------------------------------

pathway = pd.read_csv(
    PATHWAY_FILE,
    sep="\t"
)

genes = pd.read_csv(
    GENE_FILE,
    sep="\t"
)


print("\n========================================")
print("INPUT DATA")
print("========================================\n")

print("Pathway:", pathway.shape)
print("Genes  :", genes.shape)


# ------------------------------------------------------------
# Validate cell identifiers
# ------------------------------------------------------------

if pathway["cell_id"].duplicated().any():
    raise ValueError(
        "Duplicated cell IDs in pathway table."
    )

if genes["cell_id"].duplicated().any():
    raise ValueError(
        "Duplicated cell IDs in gene table."
    )


# ------------------------------------------------------------
# Merge
# ------------------------------------------------------------

gene_values = genes[
    ["cell_id"] + GENE_FEATURES
].copy()

df = pathway.merge(
    gene_values,
    on="cell_id",
    how="inner",
    validate="one_to_one"
)


print("Merged :", df.shape)


if len(df) != len(pathway):
    raise ValueError(
        "Cell loss during pathway/gene merge."
    )


# ------------------------------------------------------------
# Validate features
# ------------------------------------------------------------

ALL_FEATURES = (
    PATHWAY_FEATURES +
    GENE_FEATURES
)

missing = [
    x for x in ALL_FEATURES
    if x not in df.columns
]

if missing:
    raise ValueError(
        f"Missing features: {missing}"
    )

if df[ALL_FEATURES].isna().any().any():
    raise ValueError(
        "NA detected in feature matrix."
    )


# ------------------------------------------------------------
# Representations
# ------------------------------------------------------------

REPRESENTATIONS = {

    "pathway_only":
        PATHWAY_FEATURES,

    "mechanistic_genes":
        GENE_FEATURES,

    "combined":
        PATHWAY_FEATURES +
        GENE_FEATURES,
}


# ------------------------------------------------------------
# Developmental holdout
# ------------------------------------------------------------

train = df[
    df["age"].isin(
        ["P2", "P12"]
    )
].copy()

test = df[
    df["age"] == "P22"
].copy()


y_train = train["cell_class"]
y_test = test["cell_class"]


print("\n========================================")
print("HOLDOUT")
print("========================================\n")

print("Train:", len(train))
print("Test :", len(test))

print("\nTest class counts:")
print(
    y_test.value_counts()
)


# ------------------------------------------------------------
# Benchmark
# ------------------------------------------------------------

rows = []


for representation, features in REPRESENTATIONS.items():

    print("\n========================================")
    print(representation.upper())
    print("========================================")

    print("N features:", len(features))


    X_train = train[features]
    X_test = test[features]


    models = {

        "logistic_regression":

            Pipeline([
                (
                    "scaler",
                    StandardScaler()
                ),
                (
                    "classifier",
                    LogisticRegression(
                        class_weight="balanced",
                        max_iter=5000,
                        random_state=42
                    )
                ),
            ]),

        "random_forest":

            RandomForestClassifier(
                n_estimators=500,
                class_weight="balanced",
                random_state=42,
                n_jobs=-1
            ),
    }


    for model_name, model in models.items():

        model.fit(
            X_train,
            y_train
        )

        pred = model.predict(
            X_test
        )


        accuracy = accuracy_score(
            y_test,
            pred
        )

        balanced_accuracy = (
            balanced_accuracy_score(
                y_test,
                pred
            )
        )

        macro_f1 = f1_score(
            y_test,
            pred,
            average="macro"
        )


        print(
            f"{model_name:22s} "
            f"accuracy={accuracy:.4f} "
            f"balanced_accuracy="
            f"{balanced_accuracy:.4f} "
            f"macro_f1={macro_f1:.4f}"
        )


        rows.append({

            "representation":
                representation,

            "model":
                model_name,

            "n_features":
                len(features),

            "accuracy":
                accuracy,

            "balanced_accuracy":
                balanced_accuracy,

            "macro_f1":
                macro_f1,

            "n_train":
                len(train),

            "n_test":
                len(test),
        })


# ------------------------------------------------------------
# Results
# ------------------------------------------------------------

results = pd.DataFrame(
    rows
)

results.to_csv(
    OUTPUT_DIR /
    "representation_benchmark.tsv",
    sep="\t",
    index=False
)


print("\n========================================")
print("FINAL BENCHMARK")
print("========================================\n")

print(
    results.to_string(
        index=False
    )
)

print("\nSaved:")
print(
    OUTPUT_DIR /
    "representation_benchmark.tsv"
)

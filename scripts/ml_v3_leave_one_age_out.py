#!/usr/bin/env python3

from pathlib import Path

import pandas as pd

from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    f1_score,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


PATHWAY_FILE = Path(
    "data/processed/GSE186003/"
    "cell_metabolic_scores_v3_ucell.tsv"
)

GENE_FILE = Path(
    "data/processed/GSE186003/"
    "mechanistic_features_v3.tsv"
)

OUTPUT = Path(
    "results/ml/GSE186003/"
    "v3_leave_one_age_out.tsv"
)

OUTPUT.parent.mkdir(
    parents=True,
    exist_ok=True
)


PATHWAYS = [
    "glycolysis_UCell",
    "tca_cycle_UCell",
    "oxidative_phosphorylation_UCell",
    "glutamate_glutamine_metabolism_UCell",
    "lactate_metabolism_UCell",
    "monocarboxylate_transport_UCell",
]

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


pathway = pd.read_csv(
    PATHWAY_FILE,
    sep="\t"
)

genes = pd.read_csv(
    GENE_FILE,
    sep="\t"
)


df = pathway.merge(
    genes[["cell_id"] + GENES],
    on="cell_id",
    how="inner",
    validate="one_to_one"
)


REPRESENTATIONS = {
    "pathway_only": PATHWAYS,
    "mechanistic_genes": GENES,
    "combined": PATHWAYS + GENES,
}


AGES = [
    "P2",
    "P12",
    "P22",
]


rows = []


for test_age in AGES:

    train_ages = [
        age
        for age in AGES
        if age != test_age
    ]

    train = df[
        df["age"].isin(train_ages)
    ].copy()

    test = df[
        df["age"] == test_age
    ].copy()

    y_train = train["cell_class"]
    y_test = test["cell_class"]


    print("\n========================================")
    print(
        f"TEST {test_age} | "
        f"TRAIN {'+'.join(train_ages)}"
    )
    print("========================================")

    print(
        "Train:",
        len(train),
        "| Test:",
        len(test)
    )


    for representation, features in REPRESENTATIONS.items():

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

            acc = accuracy_score(
                y_test,
                pred
            )

            bal_acc = balanced_accuracy_score(
                y_test,
                pred
            )

            macro_f1 = f1_score(
                y_test,
                pred,
                average="macro"
            )


            rows.append({
                "test_age":
                    test_age,

                "train_ages":
                    "+".join(train_ages),

                "representation":
                    representation,

                "model":
                    model_name,

                "n_features":
                    len(features),

                "n_train":
                    len(train),

                "n_test":
                    len(test),

                "accuracy":
                    acc,

                "balanced_accuracy":
                    bal_acc,

                "macro_f1":
                    macro_f1,
            })


            print(
                f"{representation:20s} "
                f"{model_name:22s} "
                f"BA={bal_acc:.4f} "
                f"F1={macro_f1:.4f}"
            )


results = pd.DataFrame(
    rows
)

results.to_csv(
    OUTPUT,
    sep="\t",
    index=False
)


print("\n========================================")
print("FINAL RESULTS")
print("========================================\n")

print(
    results.to_string(
        index=False
    )
)

print("\nSaved:")
print(OUTPUT)

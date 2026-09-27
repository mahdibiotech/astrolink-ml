#!/usr/bin/env python3

from pathlib import Path

import pandas as pd

from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    balanced_accuracy_score,
    f1_score,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


INPUT = Path(
    "data/processed/GSE186003/"
    "cell_metabolic_scores_v3_ucell.tsv"
)

OUTPUT = Path(
    "results/ml/GSE186003/"
    "v3_ablation_study.tsv"
)

OUTPUT.parent.mkdir(
    parents=True,
    exist_ok=True
)


GLU_GLN = (
    "glutamate_glutamine_metabolism_UCell"
)

GLYCOLYSIS = "glycolysis_UCell"


FULL = [
    "glycolysis_UCell",
    "tca_cycle_UCell",
    "oxidative_phosphorylation_UCell",
    GLU_GLN,
    "lactate_metabolism_UCell",
    "monocarboxylate_transport_UCell",
]


FEATURE_SETS = {

    "full_6_pathways":
        FULL,

    "without_glutamate_glutamine":
        [
            x for x in FULL
            if x != GLU_GLN
        ],

    "glutamate_glutamine_only":
        [
            GLU_GLN
        ],

    "without_glutamate_glutamine_and_glycolysis":
        [
            x for x in FULL
            if x not in {
                GLU_GLN,
                GLYCOLYSIS
            }
        ],
}


df = pd.read_csv(
    INPUT,
    sep="\t"
)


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


rows = []


for feature_set_name, features in FEATURE_SETS.items():

    print("\n========================================")
    print(feature_set_name)
    print("========================================")

    print(
        "Features:",
        len(features)
    )

    for feature in features:
        print(" -", feature)


    X_train = train[features]
    X_test = test[features]


    models = {

        "logistic_regression": Pipeline([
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

        bal_acc = balanced_accuracy_score(
            y_test,
            pred
        )

        macro_f1 = f1_score(
            y_test,
            pred,
            average="macro"
        )

        print(
            f"{model_name:22s} "
            f"balanced_accuracy={bal_acc:.4f} "
            f"macro_f1={macro_f1:.4f}"
        )


        rows.append({
            "feature_set":
                feature_set_name,

            "model":
                model_name,

            "n_features":
                len(features),

            "balanced_accuracy":
                bal_acc,

            "macro_f1":
                macro_f1,
        })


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

#!/usr/bin/env python3

from pathlib import Path
import json

import numpy as np
import pandas as pd

from sklearn.ensemble import RandomForestClassifier
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    balanced_accuracy_score,
    classification_report,
    confusion_matrix,
    f1_score,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


# ============================================================
# AstroLink-ML
# V3 pathway-aware developmental holdout
# ============================================================

INPUT = Path(
    "data/processed/GSE186003/"
    "cell_metabolic_scores_v3_ucell.tsv"
)

RESULT_DIR = Path(
    "results/ml/GSE186003/v3_pathway_holdout"
)

RESULT_DIR.mkdir(
    parents=True,
    exist_ok=True
)


FEATURES = [
    "glycolysis_UCell",
    "tca_cycle_UCell",
    "oxidative_phosphorylation_UCell",
    "glutamate_glutamine_metabolism_UCell",
    "lactate_metabolism_UCell",
    "monocarboxylate_transport_UCell",
]

TARGET = "cell_class"

TRAIN_AGES = ["P2", "P12"]
TEST_AGE = "P22"

RANDOM_STATE = 42


# ------------------------------------------------------------
# Load
# ------------------------------------------------------------

df = pd.read_csv(
    INPUT,
    sep="\t"
)

print("\n========================================")
print("DATA")
print("========================================\n")

print("Shape:", df.shape)
print("\nAge counts:")
print(df["age"].value_counts())

print("\nClass counts:")
print(df[TARGET].value_counts())


# ------------------------------------------------------------
# Validation
# ------------------------------------------------------------

required = [
    "cell_id",
    "orig.ident",
    "age",
    TARGET,
    *FEATURES,
]

missing = [
    c for c in required
    if c not in df.columns
]

if missing:
    raise ValueError(
        f"Missing columns: {missing}"
    )

if df[FEATURES].isna().any().any():
    raise ValueError(
        "NA values detected in ML features."
    )


# ------------------------------------------------------------
# Developmental holdout
# ------------------------------------------------------------

train = df[
    df["age"].isin(TRAIN_AGES)
].copy()

test = df[
    df["age"] == TEST_AGE
].copy()


X_train = train[FEATURES]
y_train = train[TARGET]

X_test = test[FEATURES]
y_test = test[TARGET]


print("\n========================================")
print("DEVELOPMENTAL HOLDOUT")
print("========================================\n")

print(
    "Train:",
    TRAIN_AGES,
    X_train.shape
)

print(
    "Test :",
    TEST_AGE,
    X_test.shape
)

print("\nTrain classes:")
print(y_train.value_counts())

print("\nTest classes:")
print(y_test.value_counts())


# ------------------------------------------------------------
# Models
# ------------------------------------------------------------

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
                random_state=RANDOM_STATE
            )
        ),
    ]),

    "random_forest": RandomForestClassifier(
        n_estimators=500,
        class_weight="balanced",
        random_state=RANDOM_STATE,
        n_jobs=-1
    ),
}


# ------------------------------------------------------------
# Evaluation
# ------------------------------------------------------------

metrics_rows = []

classes = sorted(
    df[TARGET].unique()
)


for model_name, model in models.items():

    print("\n========================================")
    print(model_name.upper())
    print("========================================\n")

    model.fit(
        X_train,
        y_train
    )

    pred = model.predict(
        X_test
    )

    balanced_acc = balanced_accuracy_score(
        y_test,
        pred
    )

    macro_f1 = f1_score(
        y_test,
        pred,
        average="macro"
    )

    print(
        "Balanced accuracy:",
        round(balanced_acc, 6)
    )

    print(
        "Macro F1:",
        round(macro_f1, 6)
    )

    print("\nClassification report:\n")

    print(
        classification_report(
            y_test,
            pred,
            digits=4,
            zero_division=0
        )
    )


    # --------------------------------------------------------
    # Confusion matrix
    # --------------------------------------------------------

    cm = confusion_matrix(
        y_test,
        pred,
        labels=classes
    )

    cm_df = pd.DataFrame(
        cm,
        index=[
            f"true_{x}"
            for x in classes
        ],
        columns=[
            f"pred_{x}"
            for x in classes
        ]
    )

    print("Confusion matrix:")
    print(cm_df)

    cm_df.to_csv(
        RESULT_DIR /
        f"{model_name}_confusion_matrix.tsv",
        sep="\t"
    )


    # --------------------------------------------------------
    # Predictions
    # --------------------------------------------------------

    prediction_df = pd.DataFrame({
        "cell_id": test["cell_id"].values,
        "age": test["age"].values,
        "orig.ident": test["orig.ident"].values,
        "true_class": y_test.values,
        "predicted_class": pred,
    })

    prediction_df.to_csv(
        RESULT_DIR /
        f"{model_name}_predictions.tsv",
        sep="\t",
        index=False
    )


    # --------------------------------------------------------
    # Permutation importance
    #
    # Importance is evaluated directly on P22.
    # Scoring = balanced accuracy.
    # --------------------------------------------------------

    perm = permutation_importance(
        model,
        X_test,
        y_test,
        scoring="balanced_accuracy",
        n_repeats=50,
        random_state=RANDOM_STATE,
        n_jobs=-1
    )

    importance_df = pd.DataFrame({
        "feature": FEATURES,
        "importance_mean":
            perm.importances_mean,
        "importance_sd":
            perm.importances_std,
    }).sort_values(
        "importance_mean",
        ascending=False
    )

    print("\nPermutation importance:")
    print(
        importance_df.to_string(
            index=False
        )
    )

    importance_df.to_csv(
        RESULT_DIR /
        f"{model_name}_permutation_importance.tsv",
        sep="\t",
        index=False
    )


    metrics_rows.append({
        "model": model_name,
        "balanced_accuracy":
            balanced_acc,
        "macro_f1":
            macro_f1,
        "n_train":
            len(train),
        "n_test":
            len(test),
        "train_ages":
            "+".join(TRAIN_AGES),
        "test_age":
            TEST_AGE,
        "n_features":
            len(FEATURES),
    })


# ------------------------------------------------------------
# Save global metrics
# ------------------------------------------------------------

metrics = pd.DataFrame(
    metrics_rows
)

metrics.to_csv(
    RESULT_DIR /
    "model_metrics.tsv",
    sep="\t",
    index=False
)


# ------------------------------------------------------------
# Metadata
# ------------------------------------------------------------

metadata = {
    "features": FEATURES,
    "target": TARGET,
    "train_ages": TRAIN_AGES,
    "test_age": TEST_AGE,
    "random_state": RANDOM_STATE,
    "scientific_scope": (
        "Developmental holdout classification "
        "of transcriptomic metabolic states. "
        "Not external biological validation and "
        "not evidence of metabolic flux or "
        "physical cell-cell interaction."
    ),
}

with open(
    RESULT_DIR /
    "analysis_metadata.json",
    "w"
) as f:

    json.dump(
        metadata,
        f,
        indent=2
    )


print("\n========================================")
print("FINAL METRICS")
print("========================================\n")

print(
    metrics.to_string(
        index=False
    )
)

print("\nResults:")
print(RESULT_DIR)

print("\nDone.")

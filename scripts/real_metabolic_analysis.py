from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    classification_report,
    confusion_matrix,
    balanced_accuracy_score,
    f1_score,
)
from sklearn.inspection import permutation_importance


# ============================================================
# Paths
# ============================================================

INPUT = Path(
    "data/processed/GSE186003/cell_metabolic_scores.tsv"
)

TABLE_DIR = Path("results/tables/GSE186003/ml")
FIGURE_DIR = Path("results/figures/GSE186003/ml")

TABLE_DIR.mkdir(parents=True, exist_ok=True)
FIGURE_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# Features
# ============================================================

FEATURES = [
    "glycolysis_score",
    "glucose_transport_score",
    "lactate_transport_score",
    "astro_glutamate_uptake_score",
    "glutamine_synthesis_score",
    "neuronal_glutamine_use_score",
    "tca_cycle_score",
]

TARGET = "cell_class"


# ============================================================
# Load data
# ============================================================

df = pd.read_csv(INPUT, sep="\t")

print("=" * 70)
print("AstroLink-ML — real metabolic-state classification")
print("=" * 70)

print(f"\nCells: {len(df)}")
print(f"Features: {len(FEATURES)}")

print("\nClasses:")
print(df[TARGET].value_counts())

print("\nSamples:")
print(pd.crosstab(df["age"], df["orig.ident"]))


# ============================================================
# Important validation design
# ============================================================
#
# We DO NOT perform a naive random cell split.
#
# Instead:
#
# Train = P2 + P12
# Test  = P22
#
# This asks whether metabolic patterns learned at earlier
# developmental ages generalize to an unseen age/sample.
#
# IMPORTANT:
# This is a developmental holdout, not a full independent
# biological-replicate validation.
# ============================================================

train_mask = df["age"].isin(["P2", "P12"])
test_mask = df["age"] == "P22"

train_df = df.loc[train_mask].copy()
test_df = df.loc[test_mask].copy()

X_train = train_df[FEATURES]
y_train = train_df[TARGET]

X_test = test_df[FEATURES]
y_test = test_df[TARGET]


print("\nValidation design")
print("-----------------")
print(f"Train cells: {len(train_df)}")
print(f"Test cells : {len(test_df)}")

print("\nTraining ages:")
print(train_df["age"].value_counts())

print("\nTest ages:")
print(test_df["age"].value_counts())


# ============================================================
# Models
# ============================================================

models = {

    "logistic_regression": Pipeline([
        (
            "scaler",
            StandardScaler()
        ),
        (
            "classifier",
            LogisticRegression(
                max_iter=5000,
                class_weight="balanced",
                random_state=42
            )
        ),
    ]),

    "random_forest": RandomForestClassifier(
        n_estimators=500,
        class_weight="balanced",
        random_state=42,
        n_jobs=-1
    ),
}


# ============================================================
# Evaluation
# ============================================================

metrics_rows = []
predictions = {}

for model_name, model in models.items():

    print("\n" + "=" * 70)
    print(model_name)
    print("=" * 70)

    model.fit(X_train, y_train)

    pred = model.predict(X_test)

    predictions[model_name] = pred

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
        f"\nBalanced accuracy: "
        f"{balanced_acc:.4f}"
    )

    print(
        f"Macro F1: "
        f"{macro_f1:.4f}"
    )

    print("\nClassification report:")

    print(
        classification_report(
            y_test,
            pred,
            digits=4,
            zero_division=0
        )
    )

    metrics_rows.append({
        "model": model_name,
        "balanced_accuracy": balanced_acc,
        "macro_f1": macro_f1,
        "train_n": len(train_df),
        "test_n": len(test_df),
        "train_ages": "P2,P12",
        "test_age": "P22",
    })


# ============================================================
# Save metrics
# ============================================================

metrics = pd.DataFrame(metrics_rows)

metrics.to_csv(
    TABLE_DIR / "model_metrics.tsv",
    sep="\t",
    index=False
)


# ============================================================
# Confusion matrices
# ============================================================

class_order = [
    "Astrocyte",
    "GABAergic_lineage",
    "GLUergic_lineage",
]

for model_name, pred in predictions.items():

    cm = confusion_matrix(
        y_test,
        pred,
        labels=class_order
    )

    cm_df = pd.DataFrame(
        cm,
        index=class_order,
        columns=class_order
    )

    cm_df.to_csv(
        TABLE_DIR /
        f"{model_name}_confusion_matrix.tsv",
        sep="\t"
    )

    fig, ax = plt.subplots(figsize=(7, 6))

    im = ax.imshow(cm)

    ax.set_xticks(
        np.arange(len(class_order)),
        labels=class_order,
        rotation=30,
        ha="right"
    )

    ax.set_yticks(
        np.arange(len(class_order)),
        labels=class_order
    )

    ax.set_xlabel("Predicted")
    ax.set_ylabel("Observed")

    ax.set_title(
        f"{model_name}\n"
        "Train: P2+P12 | Test: P22"
    )

    for i in range(cm.shape[0]):
        for j in range(cm.shape[1]):

            ax.text(
                j,
                i,
                str(cm[i, j]),
                ha="center",
                va="center"
            )

    fig.colorbar(im, ax=ax)

    fig.tight_layout()

    fig.savefig(
        FIGURE_DIR /
        f"{model_name}_confusion_matrix.png",
        dpi=200
    )

    plt.close(fig)


# ============================================================
# Permutation importance
# ============================================================

for model_name, model in models.items():

    result = permutation_importance(
        model,
        X_test,
        y_test,
        scoring="balanced_accuracy",
        n_repeats=30,
        random_state=42,
        n_jobs=-1
    )

    importance = pd.DataFrame({
        "feature": FEATURES,
        "importance_mean":
            result.importances_mean,
        "importance_std":
            result.importances_std,
    })

    importance = importance.sort_values(
        "importance_mean",
        ascending=False
    )

    importance.to_csv(
        TABLE_DIR /
        f"{model_name}_permutation_importance.tsv",
        sep="\t",
        index=False
    )

    plot_df = importance.sort_values(
        "importance_mean"
    )

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.barh(
        plot_df["feature"],
        plot_df["importance_mean"],
        xerr=plot_df["importance_std"]
    )

    ax.set_xlabel(
        "Decrease in balanced accuracy"
    )

    ax.set_title(
        f"Permutation importance — {model_name}"
    )

    fig.tight_layout()

    fig.savefig(
        FIGURE_DIR /
        f"{model_name}_permutation_importance.png",
        dpi=200
    )

    plt.close(fig)


print("\n" + "=" * 70)
print("Final metrics")
print("=" * 70)

print(
    metrics.to_string(
        index=False
    )
)

print("\nResults written to:")
print(TABLE_DIR)
print(FIGURE_DIR)

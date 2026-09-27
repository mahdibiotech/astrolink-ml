#!/usr/bin/env python3

from pathlib import Path

import numpy as np
import pandas as pd

from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    f1_score,
)


# ============================================================
# AstroLink-ML
# Matched pathway null model
#
# Observed:
#   6 metabolic UCell pathways
#
# Null:
#   200 matched pathway architectures
#
# Developmental holdout:
#   train = P2 + P12
#   test  = P22
#
# Same RF settings for observed and null models.
# ============================================================


OBSERVED_FILE = Path(
    "data/processed/GSE186003/"
    "cell_metabolic_scores_v3_ucell.tsv"
)

NULL_FILE = Path(
    "data/processed/GSE186003/"
    "v3_matched_pathway_null_ucell_scores.tsv.gz"
)

OUTPUT_DIR = Path(
    "results/ml/GSE186003/"
    "matched_pathway_null"
)

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)


PRIMARY = [
    "glycolysis",
    "tca_cycle",
    "oxidative_phosphorylation",
    "glutamate_glutamine_metabolism",
    "lactate_metabolism",
    "monocarboxylate_transport",
]

OBSERVED_FEATURES = [
    f"{x}_UCell"
    for x in PRIMARY
]


N_NULL = 200
RANDOM_STATE = 42


# ============================================================
# Load
# ============================================================

print("\n========================================")
print("LOAD DATA")
print("========================================\n")

observed = pd.read_csv(
    OBSERVED_FILE,
    sep="\t"
)

null = pd.read_csv(
    NULL_FILE,
    sep="\t"
)


print(
    "Observed:",
    observed.shape
)

print(
    "Null:",
    null.shape
)


# ============================================================
# Validate cell alignment
# ============================================================

META = [
    "cell_id",
    "orig.ident",
    "age",
    "cell_class",
]


for col in META:

    if col not in observed.columns:
        raise ValueError(
            f"Missing observed metadata: {col}"
        )

    if col not in null.columns:
        raise ValueError(
            f"Missing null metadata: {col}"
        )


null = (
    null
    .set_index("cell_id")
    .loc[
        observed["cell_id"]
    ]
    .reset_index()
)


for col in [
    "orig.ident",
    "age",
    "cell_class",
]:

    if not np.array_equal(
        observed[col].to_numpy(),
        null[col].to_numpy(),
    ):

        raise ValueError(
            f"Metadata mismatch: {col}"
        )


print(
    "Cell/metadata alignment: OK"
)


# ============================================================
# Validate observed features
# ============================================================

missing_observed = [
    x
    for x in OBSERVED_FEATURES
    if x not in observed.columns
]

if missing_observed:

    raise ValueError(
        f"Missing observed features: "
        f"{missing_observed}"
    )


# ============================================================
# Train/test masks
# ============================================================

train_mask = (
    observed["age"]
    .isin(
        ["P2", "P12"]
    )
    .to_numpy()
)

test_mask = (
    observed["age"]
    .eq("P22")
    .to_numpy()
)


y = (
    observed[
        "cell_class"
    ]
    .to_numpy()
)

y_train = y[
    train_mask
]

y_test = y[
    test_mask
]


print("\n========================================")
print("DEVELOPMENTAL HOLDOUT")
print("========================================\n")

print(
    "Train P2+P12:",
    train_mask.sum()
)

print(
    "Test P22:",
    test_mask.sum()
)

print("\nTest class counts:")

print(
    pd.Series(
        y_test
    ).value_counts()
)


# ============================================================
# Evaluation helper
# ============================================================

def evaluate_rf(X):

    X_train = X[
        train_mask
    ]

    X_test = X[
        test_mask
    ]


    model = RandomForestClassifier(
        n_estimators=500,
        class_weight="balanced",
        random_state=RANDOM_STATE,
        n_jobs=-1,
    )


    model.fit(
        X_train,
        y_train
    )


    pred = model.predict(
        X_test
    )


    return {

        "accuracy":
            accuracy_score(
                y_test,
                pred
            ),

        "balanced_accuracy":
            balanced_accuracy_score(
                y_test,
                pred
            ),

        "macro_f1":
            f1_score(
                y_test,
                pred,
                average="macro"
            ),
    }


# ============================================================
# Observed metabolic pathways
# ============================================================

print("\n========================================")
print("OBSERVED METABOLIC PATHWAYS")
print("========================================\n")


X_observed = (
    observed[
        OBSERVED_FEATURES
    ]
    .to_numpy(
        dtype=float
    )
)


observed_metrics = (
    evaluate_rf(
        X_observed
    )
)


print(
    "Accuracy:",
    f"{observed_metrics['accuracy']:.6f}"
)

print(
    "Balanced accuracy:",
    f"{observed_metrics['balanced_accuracy']:.6f}"
)

print(
    "Macro F1:",
    f"{observed_metrics['macro_f1']:.6f}"
)


# ============================================================
# Evaluate 200 null architectures
# ============================================================

print("\n========================================")
print("NULL ARCHITECTURES")
print("========================================\n")


null_rows = []


for iteration in range(
    1,
    N_NULL + 1
):

    prefix = (
        f"null{iteration:03d}__"
    )


    feature_columns = [
        f"{prefix}{pathway}_UCell"
        for pathway in PRIMARY
    ]


    missing = [
        x
        for x in feature_columns
        if x not in null.columns
    ]


    if missing:

        raise ValueError(
            f"Iteration {iteration}: "
            f"missing columns: {missing}"
        )


    X_null = (
        null[
            feature_columns
        ]
        .to_numpy(
            dtype=float
        )
    )


    metrics = (
        evaluate_rf(
            X_null
        )
    )


    null_rows.append({

        "iteration":
            iteration,

        "accuracy":
            metrics[
                "accuracy"
            ],

        "balanced_accuracy":
            metrics[
                "balanced_accuracy"
            ],

        "macro_f1":
            metrics[
                "macro_f1"
            ],
    })


    if (
        iteration == 1
        or
        iteration % 20 == 0
    ):

        print(
            f"{iteration:3d}/"
            f"{N_NULL} | "
            f"BA="
            f"{metrics['balanced_accuracy']:.4f} | "
            f"F1="
            f"{metrics['macro_f1']:.4f}"
        )


null_results = pd.DataFrame(
    null_rows
)


# ============================================================
# Statistics
# ============================================================

def empirical_upper_p(
    observed_value,
    null_values,
):

    return (
        1
        +
        np.sum(
            null_values
            >= observed_value
        )
    ) / (
        len(null_values)
        + 1
    )


def standardized_effect(
    observed_value,
    null_values,
):

    sd = np.std(
        null_values,
        ddof=1
    )

    if sd == 0:
        return np.nan

    return (
        observed_value
        -
        np.mean(
            null_values
        )
    ) / sd


summary_rows = []


for metric in [
    "accuracy",
    "balanced_accuracy",
    "macro_f1",
]:

    observed_value = (
        observed_metrics[
            metric
        ]
    )

    values = (
        null_results[
            metric
        ]
        .to_numpy()
    )


    summary_rows.append({

        "metric":
            metric,

        "observed":
            observed_value,

        "null_mean":
            np.mean(values),

        "null_median":
            np.median(values),

        "null_sd":
            np.std(
                values,
                ddof=1
            ),

        "null_q025":
            np.quantile(
                values,
                0.025
            ),

        "null_q975":
            np.quantile(
                values,
                0.975
            ),

        "delta_vs_null_median":
            observed_value
            -
            np.median(values),

        "standardized_effect":
            standardized_effect(
                observed_value,
                values
            ),

        "n_null_ge_observed":
            int(
                np.sum(
                    values
                    >= observed_value
                )
            ),

        "empirical_p_upper":
            empirical_upper_p(
                observed_value,
                values
            ),

        "n_null":
            len(values),
    })


summary = pd.DataFrame(
    summary_rows
)


# ============================================================
# Save
# ============================================================

null_results.to_csv(
    OUTPUT_DIR /
    "matched_pathway_null_distribution.tsv",
    sep="\t",
    index=False
)

summary.to_csv(
    OUTPUT_DIR /
    "matched_pathway_null_summary.tsv",
    sep="\t",
    index=False
)


# ============================================================
# Final report
# ============================================================

print("\n========================================")
print("FINAL PATHWAY NULL MODEL")
print("========================================\n")

print(
    summary.to_string(
        index=False
    )
)


print("\n========================================")
print("NULL DISTRIBUTION")
print("========================================\n")

print(
    null_results[
        [
            "accuracy",
            "balanced_accuracy",
            "macro_f1",
        ]
    ].describe(
        percentiles=[
            .025,
            .25,
            .50,
            .75,
            .975,
        ]
    )
)


print("\nOutputs:")

print(
    OUTPUT_DIR /
    "matched_pathway_null_distribution.tsv"
)

print(
    OUTPUT_DIR /
    "matched_pathway_null_summary.tsv"
)

print("\nDone.")

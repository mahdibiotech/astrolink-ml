#!/usr/bin/env python3

from pathlib import Path

import numpy as np
import pandas as pd

from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    balanced_accuracy_score,
    f1_score,
)


# ============================================================
# AstroLink-ML
# Detection/expression-matched random gene null model
#
# Observed panel:
#   11 mechanistic metabolic genes
#
# Null:
#   200 panels of 11 genes
#   matched on global detection + normalized expression
#
# Developmental holdout:
#   train = P2 + P12
#   test  = P22
#
# IMPORTANT:
# This tests predictive specificity relative to matched genes.
# It does NOT establish causal metabolic mechanisms or
# neuron-astrocyte physical communication.
# ============================================================


MECHANISTIC_FILE = Path(
    "data/processed/GSE186003/"
    "mechanistic_features_v3.tsv"
)

CONTROL_EXPRESSION_FILE = Path(
    "data/processed/GSE186003/"
    "matched_control_expression.tsv.gz"
)

NEIGHBOR_FILE = Path(
    "results/tables/GSE186003/"
    "matched_control_neighbors.tsv"
)

OUTPUT_DIR = Path(
    "results/ml/GSE186003/"
    "matched_random_gene_null"
)

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)


TARGETS = [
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

N_NULL = 200

POOL_SIZE = 100

RANDOM_STATE = 42


# ============================================================
# Load data
# ============================================================

print("\n========================================")
print("LOAD DATA")
print("========================================\n")

mechanistic = pd.read_csv(
    MECHANISTIC_FILE,
    sep="\t"
)

controls = pd.read_csv(
    CONTROL_EXPRESSION_FILE,
    sep="\t"
)

neighbors = pd.read_csv(
    NEIGHBOR_FILE,
    sep="\t"
)


print(
    "Mechanistic table:",
    mechanistic.shape
)

print(
    "Control expression:",
    controls.shape
)

print(
    "Neighbor table:",
    neighbors.shape
)


# ============================================================
# Validate metadata alignment
# ============================================================

META = [
    "cell_id",
    "orig.ident",
    "age",
    "cell_class",
]


for col in META:

    if col not in mechanistic.columns:
        raise ValueError(
            f"Missing metadata column "
            f"in mechanistic table: {col}"
        )

    if col not in controls.columns:
        raise ValueError(
            f"Missing metadata column "
            f"in control table: {col}"
        )


if mechanistic["cell_id"].duplicated().any():
    raise ValueError(
        "Duplicated cell IDs "
        "in mechanistic table."
    )

if controls["cell_id"].duplicated().any():
    raise ValueError(
        "Duplicated cell IDs "
        "in control table."
    )


# Reorder controls explicitly
# to mechanistic cell order

controls = (
    controls
    .set_index("cell_id")
    .loc[
        mechanistic["cell_id"]
    ]
    .reset_index()
)


for col in [
    "orig.ident",
    "age",
    "cell_class",
]:

    if not np.array_equal(
        mechanistic[col].to_numpy(),
        controls[col].to_numpy(),
    ):
        raise ValueError(
            f"Metadata mismatch "
            f"after alignment: {col}"
        )


print(
    "\nCell/metadata alignment: OK"
)


# ============================================================
# Validate target genes
# ============================================================

missing_targets = [
    g
    for g in TARGETS
    if g not in mechanistic.columns
]

if missing_targets:
    raise ValueError(
        f"Missing mechanistic genes: "
        f"{missing_targets}"
    )


# ============================================================
# Construct candidate pools
# ============================================================

print("\n========================================")
print("CONTROL POOLS")
print("========================================\n")


control_columns = set(
    controls.columns
)


control_pools = {}


for target in TARGETS:

    x = (
        neighbors[
            neighbors["target_gene"]
            == target
        ]
        .sort_values(
            "rank_within_target"
        )
        .head(POOL_SIZE)
        .copy()
    )


    # Ensure expression actually exists
    x = x[
        x["gene"].isin(
            control_columns
        )
    ].copy()


    # Explicit safety:
    # no mechanistic target allowed
    x = x[
        ~x["gene"].isin(
            TARGETS
        )
    ].copy()


    if len(x) < POOL_SIZE:

        raise ValueError(
            f"{target}: only "
            f"{len(x)} usable controls "
            f"within top {POOL_SIZE}."
        )


    control_pools[target] = x

    print(
        f"{target:8s}: "
        f"{len(x)} controls | "
        f"distance "
        f"{x['distance'].min():.6f} "
        f"→ "
        f"{x['distance'].max():.6f}"
    )


# ============================================================
# Train/test split
# ============================================================

train_mask = (
    mechanistic["age"]
    .isin(
        ["P2", "P12"]
    )
    .to_numpy()
)

test_mask = (
    mechanistic["age"]
    .eq("P22")
    .to_numpy()
)


y = (
    mechanistic[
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

print("\nTest classes:")

print(
    pd.Series(y_test)
    .value_counts()
)


# ============================================================
# RF helper
# ============================================================

def evaluate_rf(
    X,
    feature_names,
):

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
        y_train,
    )

    pred = model.predict(
        X_test
    )


    ba = balanced_accuracy_score(
        y_test,
        pred
    )

    macro_f1 = f1_score(
        y_test,
        pred,
        average="macro"
    )


    return {
        "balanced_accuracy": ba,
        "macro_f1": macro_f1,
        "features":
            ";".join(feature_names),
    }


# ============================================================
# Observed mechanistic panel
# ============================================================

print("\n========================================")
print("OBSERVED MECHANISTIC PANEL")
print("========================================\n")


X_obs = (
    mechanistic[
        TARGETS
    ]
    .to_numpy(
        dtype=float
    )
)


observed = evaluate_rf(
    X_obs,
    TARGETS,
)


OBS_BA = observed[
    "balanced_accuracy"
]

OBS_F1 = observed[
    "macro_f1"
]


print(
    "Balanced accuracy:",
    f"{OBS_BA:.6f}"
)

print(
    "Macro F1:",
    f"{OBS_F1:.6f}"
)


# ============================================================
# Generate matched random panels
# ============================================================

print("\n========================================")
print("MATCHED RANDOM PANELS")
print("========================================\n")


rng = np.random.default_rng(
    RANDOM_STATE
)


null_rows = []

assignment_rows = []


for iteration in range(
    1,
    N_NULL + 1
):

    # ----------------------------------------
    # Generate one unique matched panel
    # ----------------------------------------

    success = False


    for attempt in range(1000):

        selected = {}

        used_genes = set()


        # Randomize target order to avoid
        # systematic preference when pools overlap

        target_order = list(
            TARGETS
        )

        rng.shuffle(
            target_order
        )


        failed = False


        for target in target_order:

            pool_df = (
                control_pools[
                    target
                ]
            )

            available = (
                pool_df[
                    ~pool_df[
                        "gene"
                    ].isin(
                        used_genes
                    )
                ]
            )


            if available.empty:

                failed = True
                break


            # Uniform sampling among
            # top POOL_SIZE matched genes

            chosen_index = (
                rng.integers(
                    0,
                    len(available)
                )
            )

            chosen_row = (
                available.iloc[
                    chosen_index
                ]
            )


            chosen_gene = (
                chosen_row["gene"]
            )


            selected[target] = {
                "gene":
                    chosen_gene,

                "distance":
                    float(
                        chosen_row[
                            "distance"
                        ]
                    ),
            }


            used_genes.add(
                chosen_gene
            )


        if (
            not failed
            and
            len(selected)
            == len(TARGETS)
        ):

            success = True
            break


    if not success:

        raise RuntimeError(
            f"Could not generate "
            f"unique panel "
            f"for iteration "
            f"{iteration}."
        )


    # ----------------------------------------
    # Preserve target ordering
    # ----------------------------------------

    panel_genes = [
        selected[target][
            "gene"
        ]
        for target in TARGETS
    ]


    distances = np.array(
        [
            selected[target][
                "distance"
            ]
            for target in TARGETS
        ],
        dtype=float
    )


    # Safety check

    if (
        len(set(panel_genes))
        != len(TARGETS)
    ):
        raise RuntimeError(
            "Duplicate genes "
            "inside null panel."
        )


    # ----------------------------------------
    # ML
    # ----------------------------------------

    X_null = (
        controls[
            panel_genes
        ]
        .to_numpy(
            dtype=float
        )
    )


    result = evaluate_rf(
        X_null,
        panel_genes,
    )


    null_rows.append({

        "iteration":
            iteration,

        "balanced_accuracy":
            result[
                "balanced_accuracy"
            ],

        "macro_f1":
            result[
                "macro_f1"
            ],

        "mean_match_distance":
            distances.mean(),

        "max_match_distance":
            distances.max(),

        "genes":
            ";".join(
                panel_genes
            ),
    })


    for target in TARGETS:

        assignment_rows.append({

            "iteration":
                iteration,

            "target_gene":
                target,

            "control_gene":
                selected[
                    target
                ]["gene"],

            "distance":
                selected[
                    target
                ]["distance"],
        })


    if (
        iteration % 20 == 0
        or
        iteration == 1
    ):

        print(
            f"{iteration:3d}/"
            f"{N_NULL} | "
            f"BA="
            f"{result['balanced_accuracy']:.4f} | "
            f"F1="
            f"{result['macro_f1']:.4f}"
        )


# ============================================================
# Null distribution
# ============================================================

null = pd.DataFrame(
    null_rows
)

assignments = pd.DataFrame(
    assignment_rows
)


null_ba = (
    null[
        "balanced_accuracy"
    ]
    .to_numpy()
)

null_f1 = (
    null[
        "macro_f1"
    ]
    .to_numpy()
)


# ============================================================
# Empirical statistics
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


summary = pd.DataFrame(
    [
        {
            "metric":
                "balanced_accuracy",

            "observed":
                OBS_BA,

            "null_mean":
                np.mean(
                    null_ba
                ),

            "null_median":
                np.median(
                    null_ba
                ),

            "null_sd":
                np.std(
                    null_ba,
                    ddof=1
                ),

            "null_q025":
                np.quantile(
                    null_ba,
                    0.025
                ),

            "null_q975":
                np.quantile(
                    null_ba,
                    0.975
                ),

            "delta_vs_null_median":
                OBS_BA
                -
                np.median(
                    null_ba
                ),

            "empirical_p_upper":
                empirical_upper_p(
                    OBS_BA,
                    null_ba
                ),

            "n_null":
                N_NULL,
        },

        {
            "metric":
                "macro_f1",

            "observed":
                OBS_F1,

            "null_mean":
                np.mean(
                    null_f1
                ),

            "null_median":
                np.median(
                    null_f1
                ),

            "null_sd":
                np.std(
                    null_f1,
                    ddof=1
                ),

            "null_q025":
                np.quantile(
                    null_f1,
                    0.025
                ),

            "null_q975":
                np.quantile(
                    null_f1,
                    0.975
                ),

            "delta_vs_null_median":
                OBS_F1
                -
                np.median(
                    null_f1
                ),

            "empirical_p_upper":
                empirical_upper_p(
                    OBS_F1,
                    null_f1
                ),

            "n_null":
                N_NULL,
        },
    ]
)


# ============================================================
# Save
# ============================================================

null.to_csv(
    OUTPUT_DIR /
    "matched_random_null_distribution.tsv",
    sep="\t",
    index=False
)

assignments.to_csv(
    OUTPUT_DIR /
    "matched_random_panel_assignments.tsv",
    sep="\t",
    index=False
)

summary.to_csv(
    OUTPUT_DIR /
    "matched_random_null_summary.tsv",
    sep="\t",
    index=False
)


# ============================================================
# Final report
# ============================================================

print("\n========================================")
print("FINAL NULL MODEL")
print("========================================\n")

print(
    summary.to_string(
        index=False
    )
)


print("\n========================================")
print("MATCHING QC")
print("========================================\n")

print(
    "Mean panel matching distance:",
    null[
        "mean_match_distance"
    ].mean()
)

print(
    "Maximum distance "
    "across all selected controls:",
    null[
        "max_match_distance"
    ].max()
)


print("\nOutputs:")

print(
    OUTPUT_DIR /
    "matched_random_null_distribution.tsv"
)

print(
    OUTPUT_DIR /
    "matched_random_panel_assignments.tsv"
)

print(
    OUTPUT_DIR /
    "matched_random_null_summary.tsv"
)

print("\nDone.")

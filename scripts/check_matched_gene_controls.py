#!/usr/bin/env python3

from pathlib import Path

import numpy as np
import pandas as pd


INPUT = Path(
    "results/tables/GSE186003/"
    "gene_matching_universe.tsv"
)

OUTPUT_SUMMARY = Path(
    "results/tables/GSE186003/"
    "matched_control_candidate_summary.tsv"
)

OUTPUT_NEIGHBORS = Path(
    "results/tables/GSE186003/"
    "matched_control_neighbors.tsv"
)

OUTPUT_SUMMARY.parent.mkdir(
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

N_NEIGHBORS = 200


# ------------------------------------------------------------
# Load
# ------------------------------------------------------------

df = pd.read_csv(
    INPUT,
    sep="\t"
)

print("\n========================================")
print("MATCHING UNIVERSE")
print("========================================\n")

print("Total genes:", len(df))


# ------------------------------------------------------------
# Keep genes detected at least once
# ------------------------------------------------------------

universe = df[
    df["n_detected_cells"] > 0
].copy()

print("Detected genes:", len(universe))


# ------------------------------------------------------------
# Exclude target genes from control universe
# ------------------------------------------------------------

controls = universe[
    ~universe["gene"].isin(TARGETS)
].copy()

print("Potential controls:", len(controls))


# ------------------------------------------------------------
# Rank-based normalization
#
# percentile ∈ [0, 1]
# ------------------------------------------------------------

universe["detection_rank"] = (
    universe["detection_pct"]
    .rank(
        method="average",
        pct=True
    )
)

universe["expression_rank"] = (
    universe["mean_expression"]
    .rank(
        method="average",
        pct=True
    )
)


# Recreate controls after ranks have been calculated
controls = universe[
    ~universe["gene"].isin(TARGETS)
].copy()


# ------------------------------------------------------------
# Find nearest matched controls
# ------------------------------------------------------------

summary_rows = []
neighbor_rows = []


for target in TARGETS:

    target_row = universe[
        universe["gene"] == target
    ]

    if len(target_row) != 1:
        raise ValueError(
            f"Target not uniquely found: {target}"
        )

    target_row = target_row.iloc[0]


    tmp = controls.copy()


    # Euclidean distance in percentile space
    tmp["distance"] = np.sqrt(
        (
            tmp["detection_rank"]
            - target_row["detection_rank"]
        ) ** 2
        +
        (
            tmp["expression_rank"]
            - target_row["expression_rank"]
        ) ** 2
    )


    tmp = tmp.sort_values(
        "distance",
        ascending=True
    ).head(N_NEIGHBORS)


    tmp = tmp.copy()

    tmp["target_gene"] = target

    tmp["target_detection_pct"] = (
        target_row["detection_pct"]
    )

    tmp["target_mean_expression"] = (
        target_row["mean_expression"]
    )

    tmp["rank_within_target"] = (
        np.arange(1, len(tmp) + 1)
    )


    neighbor_rows.append(
        tmp[
            [
                "target_gene",
                "rank_within_target",
                "gene",
                "distance",
                "target_detection_pct",
                "detection_pct",
                "target_mean_expression",
                "mean_expression",
                "detection_rank",
                "expression_rank",
            ]
        ]
    )


    summary_rows.append({

        "target_gene":
            target,

        "target_detection_pct":
            target_row["detection_pct"],

        "target_mean_expression":
            target_row["mean_expression"],

        "nearest_distance":
            tmp["distance"].iloc[0],

        "distance_10":
            tmp["distance"].iloc[
                min(9, len(tmp) - 1)
            ],

        "distance_50":
            tmp["distance"].iloc[
                min(49, len(tmp) - 1)
            ],

        "distance_100":
            tmp["distance"].iloc[
                min(99, len(tmp) - 1)
            ],

        "distance_200":
            tmp["distance"].iloc[
                len(tmp) - 1
            ],

        "nearest_gene":
            tmp["gene"].iloc[0],

        "nearest_detection_pct":
            tmp["detection_pct"].iloc[0],

        "nearest_mean_expression":
            tmp["mean_expression"].iloc[0],
    })


summary = pd.DataFrame(
    summary_rows
)

neighbors = pd.concat(
    neighbor_rows,
    ignore_index=True
)


# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

summary.to_csv(
    OUTPUT_SUMMARY,
    sep="\t",
    index=False
)

neighbors.to_csv(
    OUTPUT_NEIGHBORS,
    sep="\t",
    index=False
)


# ------------------------------------------------------------
# Report
# ------------------------------------------------------------

print("\n========================================")
print("TARGET MATCHING SUMMARY")
print("========================================\n")

print(
    summary.to_string(
        index=False
    )
)


print("\n========================================")
print("TOP 5 CONTROLS PER TARGET")
print("========================================\n")

for target in TARGETS:

    print(f"\n--- {target} ---")

    x = neighbors[
        neighbors["target_gene"] == target
    ].head(5)

    print(
        x[
            [
                "gene",
                "distance",
                "detection_pct",
                "mean_expression",
            ]
        ].to_string(
            index=False
        )
    )


print("\nSaved:")
print(OUTPUT_SUMMARY)
print(OUTPUT_NEIGHBORS)

#!/usr/bin/env python3

from pathlib import Path
import numpy as np
import pandas as pd


SIGNATURE_FILE = Path(
    "config/signatures/v3_pathway_genes.tsv"
)

UNIVERSE_FILE = Path(
    "results/tables/GSE186003/"
    "gene_matching_universe.tsv"
)

OUTPUT_SUMMARY = Path(
    "results/tables/GSE186003/"
    "pathway_gene_matched_control_summary.tsv"
)

OUTPUT_NEIGHBORS = Path(
    "results/tables/GSE186003/"
    "pathway_gene_matched_control_neighbors.tsv"
)

OUTPUT_SUMMARY.parent.mkdir(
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

N_NEIGHBORS = 200


# ============================================================
# Load signatures
# ============================================================

sig = pd.read_csv(
    SIGNATURE_FILE,
    sep="\t"
)

present = (
    sig["present_in_dataset"]
    .astype(str)
    .str.lower()
    .eq("true")
)

sig = sig[
    present &
    sig["feature_id"].isin(PRIMARY)
].copy()


observed_genes = sorted(
    sig["gene"].unique()
)


print("\n========================================")
print("OBSERVED PATHWAY ARCHITECTURE")
print("========================================\n")

print(
    "Memberships:",
    len(sig)
)

print(
    "Unique genes:",
    len(observed_genes)
)


# ============================================================
# Membership structure
# ============================================================

membership = (
    sig.groupby("gene")["feature_id"]
    .agg(
        lambda x:
        ";".join(
            sorted(set(x))
        )
    )
    .rename("membership_pattern")
)


membership_count = (
    sig.groupby("gene")["feature_id"]
    .nunique()
    .rename("n_pathways")
)


# ============================================================
# Matching universe
# ============================================================

universe = pd.read_csv(
    UNIVERSE_FILE,
    sep="\t"
)


# Keep the complete assay gene universe.
#
# Some genes are structurally present in the Seurat RNA assay
# but have zero detected counts in this selected cell subset.
# They must remain eligible for matching so that zero-detected
# genes in the observed signatures can be matched to comparable
# zero-detected control genes.

universe = universe.copy()


# Percentile ranks computed BEFORE excluding pathway genes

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


# ============================================================
# Verify all observed genes available
# ============================================================

missing = sorted(
    set(observed_genes)
    -
    set(universe["gene"])
)

if missing:
    raise ValueError(
        f"Observed genes absent from universe: "
        f"{missing}"
    )


# ============================================================
# Control universe
#
# IMPORTANT:
# exclude ALL genes belonging to the real
# metabolic pathways.
# ============================================================

controls = universe[
    ~universe["gene"].isin(
        observed_genes
    )
].copy()


print(
    "Potential control genes:",
    len(controls)
)


# ============================================================
# Nearest-neighbour matching
# ============================================================

summary_rows = []
neighbor_rows = []


for i, target in enumerate(
    observed_genes,
    start=1
):

    target_row = universe[
        universe["gene"] == target
    ].iloc[0]


    distance = np.sqrt(

        (
            controls["detection_rank"]
            - target_row["detection_rank"]
        ) ** 2

        +

        (
            controls["expression_rank"]
            - target_row["expression_rank"]
        ) ** 2

    )


    tmp = controls[
        [
            "gene",
            "n_detected_cells",
            "detection_pct",
            "mean_expression",
            "detection_rank",
            "expression_rank",
        ]
    ].copy()


    tmp["distance"] = distance.to_numpy()


    tmp = (
        tmp
        .sort_values(
            "distance"
        )
        .head(
            N_NEIGHBORS
        )
        .reset_index(
            drop=True
        )
    )


    tmp["target_gene"] = target

    tmp["rank_within_target"] = (
        np.arange(
            1,
            len(tmp) + 1
        )
    )


    tmp["target_detection_pct"] = (
        target_row[
            "detection_pct"
        ]
    )

    tmp["target_mean_expression"] = (
        target_row[
            "mean_expression"
        ]
    )

    tmp["membership_pattern"] = (
        membership.loc[target]
    )

    tmp["n_pathways"] = (
        membership_count.loc[target]
    )


    neighbor_rows.append(
        tmp
    )


    summary_rows.append({

        "target_gene":
            target,

        "n_pathways":
            membership_count.loc[target],

        "membership_pattern":
            membership.loc[target],

        "target_detection_pct":
            target_row["detection_pct"],

        "target_mean_expression":
            target_row["mean_expression"],

        "nearest_distance":
            tmp["distance"].iloc[0],

        "distance_10":
            tmp["distance"].iloc[9],

        "distance_50":
            tmp["distance"].iloc[49],

        "distance_100":
            tmp["distance"].iloc[99],

        "distance_200":
            tmp["distance"].iloc[199],

        "nearest_gene":
            tmp["gene"].iloc[0],

        "nearest_detection_pct":
            tmp["detection_pct"].iloc[0],

        "nearest_mean_expression":
            tmp["mean_expression"].iloc[0],
    })


    if (
        i % 50 == 0
        or i == len(observed_genes)
    ):

        print(
            f"Processed "
            f"{i}/"
            f"{len(observed_genes)}"
        )


# ============================================================
# Save
# ============================================================

summary = pd.DataFrame(
    summary_rows
)

neighbors = pd.concat(
    neighbor_rows,
    ignore_index=True
)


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


# ============================================================
# Global matching QC
# ============================================================

print("\n========================================")
print("GLOBAL MATCHING QC")
print("========================================\n")


for column in [
    "nearest_distance",
    "distance_10",
    "distance_50",
    "distance_100",
    "distance_200",
]:

    x = summary[column]

    print(
        f"{column:18s} "
        f"median={x.median():.6f} "
        f"q95={x.quantile(.95):.6f} "
        f"max={x.max():.6f}"
    )


print("\n========================================")
print("WORST 20 TARGETS @ DISTANCE_100")
print("========================================\n")


worst = (
    summary
    .sort_values(
        "distance_100",
        ascending=False
    )
    .head(20)
)


print(
    worst[
        [
            "target_gene",
            "n_pathways",
            "target_detection_pct",
            "target_mean_expression",
            "distance_10",
            "distance_50",
            "distance_100",
            "nearest_gene",
        ]
    ].to_string(
        index=False
    )
)


print("\n========================================")
print("OUTPUTS")
print("========================================\n")

print(OUTPUT_SUMMARY)
print(OUTPUT_NEIGHBORS)

print("\nDone.")

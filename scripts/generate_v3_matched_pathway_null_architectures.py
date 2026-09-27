#!/usr/bin/env python3

from pathlib import Path

import numpy as np
import pandas as pd


SIGNATURE_FILE = Path(
    "config/signatures/v3_pathway_genes.tsv"
)

NEIGHBOR_FILE = Path(
    "results/tables/GSE186003/"
    "pathway_gene_matched_control_neighbors.tsv"
)

OUTPUT_DIR = Path(
    "results/null/GSE186003/"
    "v3_matched_pathway_architectures"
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

N_NULL = 200

POOL_SIZE = 100

RANDOM_STATE = 42


# ============================================================
# Observed architecture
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
    present
    &
    sig["feature_id"].isin(PRIMARY)
].copy()


# One row per observed gene/pathway membership
sig = sig[
    [
        "feature_id",
        "gene",
    ]
].drop_duplicates()


observed_genes = sorted(
    sig["gene"].unique()
)


membership_map = (
    sig.groupby("gene")["feature_id"]
    .agg(list)
    .to_dict()
)


print("\n========================================")
print("OBSERVED ARCHITECTURE")
print("========================================\n")

print("Memberships:", len(sig))
print("Unique genes:", len(observed_genes))

print("\nPathway sizes:")

observed_sizes = (
    sig.groupby("feature_id")["gene"]
    .nunique()
)

print(
    observed_sizes.to_string()
)


# ============================================================
# Candidate controls
# ============================================================

neighbors = pd.read_csv(
    NEIGHBOR_FILE,
    sep="\t"
)


neighbors = (
    neighbors
    .sort_values(
        [
            "target_gene",
            "rank_within_target"
        ]
    )
    .groupby(
        "target_gene",
        group_keys=False
    )
    .head(
        POOL_SIZE
    )
    .copy()
)


missing_targets = (
    set(observed_genes)
    -
    set(neighbors["target_gene"])
)

if missing_targets:

    raise ValueError(
        f"Missing control pools: "
        f"{sorted(missing_targets)}"
    )


pools = {}

for target in observed_genes:

    x = neighbors[
        neighbors["target_gene"]
        == target
    ].copy()

    if len(x) < POOL_SIZE:

        raise ValueError(
            f"{target}: only "
            f"{len(x)} candidates."
        )

    pools[target] = x


# ============================================================
# Random matched architectures
# ============================================================

rng = np.random.default_rng(
    RANDOM_STATE
)


architecture_rows = []

assignment_rows = []

qc_rows = []


for iteration in range(
    1,
    N_NULL + 1
):

    success = False


    # Multiple attempts in case overlapping
    # candidate pools cause collisions.
    for attempt in range(
        1,
        501
    ):

        used_controls = set()

        assignment = {}


        # Random order avoids systematic advantage
        # to any particular observed gene.
        target_order = (
            observed_genes.copy()
        )

        rng.shuffle(
            target_order
        )


        failed = False


        for target in target_order:

            pool = pools[
                target
            ]

            available = pool[
                ~pool["gene"].isin(
                    used_controls
                )
            ]


            if available.empty:

                failed = True
                break


            # Uniform sampling among the top
            # matched candidates.
            chosen_idx = rng.integers(
                0,
                len(available)
            )

            chosen = available.iloc[
                chosen_idx
            ]


            control_gene = (
                chosen["gene"]
            )


            assignment[target] = {
                "control_gene":
                    control_gene,

                "distance":
                    float(
                        chosen["distance"]
                    ),

                "candidate_rank":
                    int(
                        chosen[
                            "rank_within_target"
                        ]
                    ),
            }


            used_controls.add(
                control_gene
            )


        if (
            not failed
            and
            len(assignment)
            == len(observed_genes)
        ):

            success = True
            break


    if not success:

        raise RuntimeError(
            f"Could not generate "
            f"architecture "
            f"{iteration} "
            f"after 500 attempts."
        )


    # --------------------------------------------------------
    # Assignment table
    # --------------------------------------------------------

    distances = []

    ranks = []


    for target in observed_genes:

        control = (
            assignment[target][
                "control_gene"
            ]
        )

        distance = (
            assignment[target][
                "distance"
            ]
        )

        candidate_rank = (
            assignment[target][
                "candidate_rank"
            ]
        )


        distances.append(
            distance
        )

        ranks.append(
            candidate_rank
        )


        pathways = (
            membership_map[
                target
            ]
        )


        assignment_rows.append({
            "iteration":
                iteration,

            "target_gene":
                target,

            "control_gene":
                control,

            "distance":
                distance,

            "candidate_rank":
                candidate_rank,

            "n_pathways":
                len(pathways),

            "membership_pattern":
                ";".join(
                    sorted(pathways)
                ),
        })


        # Critical step:
        # control inherits EVERY pathway
        # membership of the observed gene.

        for pathway in pathways:

            architecture_rows.append({
                "iteration":
                    iteration,

                "feature_id":
                    pathway,

                "target_gene":
                    target,

                "control_gene":
                    control,

                "distance":
                    distance,
            })


    # --------------------------------------------------------
    # Architecture validation
    # --------------------------------------------------------

    this_arch = pd.DataFrame(
        [
            row
            for row in architecture_rows
            if row["iteration"]
            == iteration
        ]
    )


    n_memberships = len(
        this_arch
    )

    n_unique_controls = (
        this_arch[
            "control_gene"
        ]
        .nunique()
    )


    sizes = (
        this_arch
        .groupby(
            "feature_id"
        )["control_gene"]
        .nunique()
    )


    if n_memberships != len(sig):

        raise RuntimeError(
            f"Iteration {iteration}: "
            f"membership count changed "
            f"({n_memberships} != {len(sig)})."
        )


    if (
        n_unique_controls
        != len(observed_genes)
    ):

        raise RuntimeError(
            f"Iteration {iteration}: "
            f"unique gene count changed "
            f"({n_unique_controls} != "
            f"{len(observed_genes)})."
        )


    for pathway in PRIMARY:

        observed_n = int(
            observed_sizes.loc[
                pathway
            ]
        )

        null_n = int(
            sizes.loc[
                pathway
            ]
        )

        if observed_n != null_n:

            raise RuntimeError(
                f"Iteration {iteration}: "
                f"{pathway} size changed "
                f"({null_n} != "
                f"{observed_n})."
            )


    qc_rows.append({
        "iteration":
            iteration,

        "generation_attempts":
            attempt,

        "n_memberships":
            n_memberships,

        "n_unique_genes":
            n_unique_controls,

        "mean_distance":
            float(
                np.mean(
                    distances
                )
            ),

        "median_distance":
            float(
                np.median(
                    distances
                )
            ),

        "max_distance":
            float(
                np.max(
                    distances
                )
            ),

        "mean_candidate_rank":
            float(
                np.mean(
                    ranks
                )
            ),

        "max_candidate_rank":
            int(
                np.max(
                    ranks
                )
            ),
    })


    if (
        iteration == 1
        or
        iteration % 20 == 0
    ):

        print(
            f"{iteration:3d}/"
            f"{N_NULL} | "
            f"mean_distance="
            f"{np.mean(distances):.5f} | "
            f"max_distance="
            f"{np.max(distances):.5f} | "
            f"attempts="
            f"{attempt}"
        )


# ============================================================
# Save
# ============================================================

architectures = pd.DataFrame(
    architecture_rows
)

assignments = pd.DataFrame(
    assignment_rows
)

qc = pd.DataFrame(
    qc_rows
)


architecture_file = (
    OUTPUT_DIR /
    "matched_pathway_architectures.tsv.gz"
)

assignment_file = (
    OUTPUT_DIR /
    "matched_pathway_assignments.tsv.gz"
)

qc_file = (
    OUTPUT_DIR /
    "matched_pathway_architecture_qc.tsv"
)


architectures.to_csv(
    architecture_file,
    sep="\t",
    index=False,
    compression="gzip"
)

assignments.to_csv(
    assignment_file,
    sep="\t",
    index=False,
    compression="gzip"
)

qc.to_csv(
    qc_file,
    sep="\t",
    index=False
)


# ============================================================
# Final report
# ============================================================

print("\n========================================")
print("FINAL QC")
print("========================================\n")

print(
    qc[
        [
            "mean_distance",
            "median_distance",
            "max_distance",
            "mean_candidate_rank",
            "generation_attempts",
        ]
    ].describe(
        percentiles=[
            .025,
            .5,
            .975
        ]
    )
)


print("\nArchitecture rows:")
print(
    len(architectures)
)

print("\nExpected:")
print(
    N_NULL * len(sig)
)


print("\nUnique iterations:")
print(
    architectures[
        "iteration"
    ].nunique()
)


print("\nOutputs:")
print(architecture_file)
print(assignment_file)
print(qc_file)

print("\nDone.")

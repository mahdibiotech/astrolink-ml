from pathlib import Path

import numpy as np
import pandas as pd


INPUT = Path(
    "data/processed/GSE186003/cell_metabolic_scores.tsv"
)

OUTPUT_DIR = Path(
    "data/processed/GSE186003/pairs"
)

TABLE_DIR = Path(
    "results/tables/GSE186003/pairs"
)

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)

TABLE_DIR.mkdir(
    parents=True,
    exist_ok=True
)


# ------------------------------------------------------------
# Configuration
# ------------------------------------------------------------

AGES = [
    "P2",
    "P12",
    "P22",
]

NEURONAL_CLASSES = [
    "GABAergic_lineage",
    "GLUergic_lineage",
]

RANDOM_STATE = 42

# Avoid millions of pseudo-independent pairs.
# We sample a fixed number for descriptive/robustness analyses.

MAX_PAIRS_PER_RELATION = 10000


# ------------------------------------------------------------
# Load scores
# ------------------------------------------------------------

df = pd.read_csv(
    INPUT,
    sep="\t"
)

print("=" * 72)
print("AstroLink-ML — pairwise metabolic compatibility")
print("=" * 72)

print(
    f"\nLoaded {len(df)} cells."
)


# ------------------------------------------------------------
# Pair construction
# ------------------------------------------------------------

rng = np.random.default_rng(
    RANDOM_STATE
)

all_pairs = []


for age in AGES:

    astro = df[
        (df["age"] == age) &
        (df["cell_class"] == "Astrocyte")
    ].copy()

    print(
        f"\n{age}: {len(astro)} astrocytes"
    )

    for neuronal_class in NEURONAL_CLASSES:

        neuron = df[
            (df["age"] == age) &
            (df["cell_class"] == neuronal_class)
        ].copy()

        total_possible = (
            len(astro) * len(neuron)
        )

        print(
            f"  {neuronal_class}: "
            f"{len(neuron)} cells, "
            f"{total_possible:,} possible pairs"
        )

        if total_possible == 0:
            continue

        n_pairs = min(
            MAX_PAIRS_PER_RELATION,
            total_possible
        )

        # ----------------------------------------------------
        # Sample pair indices
        # ----------------------------------------------------

        if n_pairs == total_possible:

            astro_idx = np.repeat(
                np.arange(len(astro)),
                len(neuron)
            )

            neuron_idx = np.tile(
                np.arange(len(neuron)),
                len(astro)
            )

        else:

            sampled_flat = rng.choice(
                total_possible,
                size=n_pairs,
                replace=False
            )

            astro_idx = (
                sampled_flat // len(neuron)
            )

            neuron_idx = (
                sampled_flat % len(neuron)
            )

        a = astro.iloc[
            astro_idx
        ].reset_index(drop=True)

        n = neuron.iloc[
            neuron_idx
        ].reset_index(drop=True)

        # ----------------------------------------------------
        # Pairwise features
        # ----------------------------------------------------

        pair = pd.DataFrame({
            "age": age,

            "neuronal_class":
                neuronal_class,

            "astro_id":
                a["cell_id"].values,

            "neuronal_id":
                n["cell_id"].values,

            # Raw components

            "astro_glutamate_uptake":
                a[
                    "astro_glutamate_uptake_score"
                ].values,

            "astro_glutamine_synthesis":
                a[
                    "glutamine_synthesis_score"
                ].values,

            "astro_lactate_transport":
                a[
                    "lactate_transport_score"
                ].values,

            "astro_glycolysis":
                a[
                    "glycolysis_score"
                ].values,

            "neuronal_glutamine_use":
                n[
                    "neuronal_glutamine_use_score"
                ].values,

            "neuronal_lactate_transport":
                n[
                    "lactate_transport_score"
                ].values,

            "neuronal_tca":
                n[
                    "tca_cycle_score"
                ].values,

            "neuronal_glycolysis":
                n[
                    "glycolysis_score"
                ].values,
        })

        # ----------------------------------------------------
        # Complementarity features
        # ----------------------------------------------------

        pair[
            "glutamate_glutamine_compatibility"
        ] = (
            pair[
                "astro_glutamate_uptake"
            ]
            *
            pair[
                "neuronal_glutamine_use"
            ]
        )

        pair[
            "glutamine_cycle_compatibility"
        ] = (
            pair[
                "astro_glutamine_synthesis"
            ]
            *
            pair[
                "neuronal_glutamine_use"
            ]
        )

        pair[
            "lactate_compatibility"
        ] = (
            pair[
                "astro_lactate_transport"
            ]
            *
            pair[
                "neuronal_lactate_transport"
            ]
        )

        pair[
            "energy_compatibility"
        ] = (
            pair[
                "astro_glycolysis"
            ]
            *
            pair[
                "neuronal_tca"
            ]
        )

        all_pairs.append(
            pair
        )


# ------------------------------------------------------------
# Combine
# ------------------------------------------------------------

pairs = pd.concat(
    all_pairs,
    ignore_index=True
)

print(
    f"\nGenerated {len(pairs):,} sampled pairs."
)


# ------------------------------------------------------------
# Save pair table
# ------------------------------------------------------------

pairs.to_csv(
    OUTPUT_DIR /
    "metabolic_pair_features.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip"
)


# ------------------------------------------------------------
# Descriptive summaries
# ------------------------------------------------------------

COMPATIBILITY_FEATURES = [
    "glutamate_glutamine_compatibility",
    "glutamine_cycle_compatibility",
    "lactate_compatibility",
    "energy_compatibility",
]


summary = (
    pairs
    .groupby(
        [
            "age",
            "neuronal_class"
        ],
        observed=True
    )[COMPATIBILITY_FEATURES]
    .agg(
        [
            "mean",
            "median",
            "std"
        ]
    )
)

summary.columns = [
    "_".join(col)
    for col in summary.columns
]

summary = (
    summary
    .reset_index()
)

summary.to_csv(
    TABLE_DIR /
    "pairwise_compatibility_summary.tsv",
    sep="\t",
    index=False
)


# ------------------------------------------------------------
# Pair counts
# ------------------------------------------------------------

counts = (
    pairs
    .groupby(
        [
            "age",
            "neuronal_class"
        ],
        observed=True
    )
    .size()
    .reset_index(
        name="sampled_pairs"
    )
)

counts.to_csv(
    TABLE_DIR /
    "pair_counts.tsv",
    sep="\t",
    index=False
)


print("\nPair counts:")
print(
    counts.to_string(
        index=False
    )
)

print("\nCompatibility summary:")
print(
    summary.to_string(
        index=False
    )
)

print(
    "\nIMPORTANT:"
    "\nThese are transcriptomic compatibility features,"
    "\nNOT experimentally observed cell-cell interactions."
)

print("\nDone.")

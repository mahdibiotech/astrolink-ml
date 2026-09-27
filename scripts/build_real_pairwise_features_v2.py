from pathlib import Path

import numpy as np
import pandas as pd


INPUT = Path(
    "data/processed/GSE186003/cell_metabolic_scores.tsv"
)

OUTPUT_DIR = Path(
    "data/processed/GSE186003/pairs_v2"
)

TABLE_DIR = Path(
    "results/tables/GSE186003/pairs_v2"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
TABLE_DIR.mkdir(parents=True, exist_ok=True)


AGES = ["P2", "P12", "P22"]

NEURONAL_CLASSES = [
    "GABAergic_lineage",
    "GLUergic_lineage",
]

MAX_PAIRS = 10000
SEED = 42

rng = np.random.default_rng(SEED)


# ============================================================
# Load
# ============================================================

df = pd.read_csv(INPUT, sep="\t")


# ============================================================
# Positive standardized activity
# ============================================================

BASE_SCORES = [
    "glycolysis_score",
    "glucose_transport_score",
    "lactate_transport_score",
    "astro_glutamate_uptake_score",
    "glutamine_synthesis_score",
    "neuronal_glutamine_use_score",
    "tca_cycle_score",
]


for score in BASE_SCORES:

    z_col = score.replace(
        "_score",
        "_z"
    )

    # Standardize separately within age × cell class.
    # This removes gross differences in score scale between
    # populations before pairwise compatibility is calculated.

    df[z_col] = (
        df.groupby(
            ["age", "cell_class"]
        )[score]
        .transform(
            lambda x:
            (x - x.mean()) /
            x.std(ddof=0)
            if x.std(ddof=0) > 0
            else 0.0
        )
    )

    activity_col = score.replace(
        "_score",
        "_activity"
    )

    # Positive activity:
    # values below the group mean become 0.

    df[activity_col] = np.maximum(
        df[z_col],
        0.0
    )


# ============================================================
# Compatibility function
# ============================================================

def geometric_compatibility(a, b):

    return np.sqrt(
        np.maximum(a, 0.0)
        *
        np.maximum(b, 0.0)
    )


# ============================================================
# Build pairs
# ============================================================

pair_tables = []


for age in AGES:

    astro = df[
        (df["age"] == age)
        &
        (df["cell_class"] == "Astrocyte")
    ].reset_index(drop=True)

    for neuronal_class in NEURONAL_CLASSES:

        neuronal = df[
            (df["age"] == age)
            &
            (df["cell_class"] == neuronal_class)
        ].reset_index(drop=True)

        total = len(astro) * len(neuronal)

        if total == 0:
            continue

        n = min(
            total,
            MAX_PAIRS
        )

        if n == total:

            flat = np.arange(total)

        else:

            flat = rng.choice(
                total,
                size=n,
                replace=False
            )

        ai = flat // len(neuronal)
        ni = flat % len(neuronal)

        a = astro.iloc[ai].reset_index(drop=True)
        ncell = neuronal.iloc[ni].reset_index(drop=True)

        pair = pd.DataFrame({

            "age":
                age,

            "neuronal_class":
                neuronal_class,

            "astro_id":
                a["cell_id"].values,

            "neuronal_id":
                ncell["cell_id"].values,
        })


        # ----------------------------------------------------
        # Glutamate -> glutamine axis
        # ----------------------------------------------------

        pair[
            "glutamate_glutamine_compatibility"
        ] = geometric_compatibility(

            a[
                "astro_glutamate_uptake_activity"
            ].values,

            ncell[
                "neuronal_glutamine_use_activity"
            ].values
        )


        # ----------------------------------------------------
        # Astro glutamine synthesis -> neuronal use
        # ----------------------------------------------------

        pair[
            "glutamine_cycle_compatibility"
        ] = geometric_compatibility(

            a[
                "glutamine_synthesis_activity"
            ].values,

            ncell[
                "neuronal_glutamine_use_activity"
            ].values
        )


        # ----------------------------------------------------
        # Lactate-related co-activity
        # ----------------------------------------------------

        pair[
            "lactate_compatibility"
        ] = geometric_compatibility(

            a[
                "lactate_transport_activity"
            ].values,

            ncell[
                "lactate_transport_activity"
            ].values
        )


        # ----------------------------------------------------
        # Energetic complementarity
        # ----------------------------------------------------

        pair[
            "energy_compatibility"
        ] = geometric_compatibility(

            a[
                "glycolysis_activity"
            ].values,

            ncell[
                "tca_cycle_activity"
            ].values
        )


        pair_tables.append(pair)


pairs = pd.concat(
    pair_tables,
    ignore_index=True
)


# ============================================================
# Overall compatibility
# ============================================================

FEATURES = [
    "glutamate_glutamine_compatibility",
    "glutamine_cycle_compatibility",
    "lactate_compatibility",
    "energy_compatibility",
]


pairs[
    "overall_compatibility"
] = pairs[FEATURES].mean(axis=1)


# ============================================================
# Export
# ============================================================

pairs.to_csv(
    OUTPUT_DIR /
    "metabolic_pair_features_v2.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip"
)


summary = (
    pairs
    .groupby(
        ["age", "neuronal_class"]
    )[FEATURES + ["overall_compatibility"]]
    .agg(
        ["mean", "median", "std"]
    )
)

summary.columns = [
    "_".join(x)
    for x in summary.columns
]

summary = summary.reset_index()


summary.to_csv(
    TABLE_DIR /
    "pairwise_compatibility_v2_summary.tsv",
    sep="\t",
    index=False
)


print("=" * 72)
print("AstroLink-ML — compatibility V2")
print("=" * 72)

print(
    f"\nPairs: {len(pairs):,}"
)

print("\nSummary:\n")

print(
    summary.to_string(index=False)
)

print(
    "\nInterpretation:"
    "\nScores quantify positive transcriptomic"
    "\nco-activity/complementarity."
    "\nThey are NOT physical interaction probabilities."
)

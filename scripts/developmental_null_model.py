from pathlib import Path

import numpy as np
import pandas as pd


INPUT = Path(
    "data/processed/GSE186003/cell_metabolic_scores.tsv"
)

OUT_TABLE = Path(
    "results/tables/GSE186003/pairs_v2/developmental_null_model.tsv"
)

OUT_NULL = Path(
    "results/tables/GSE186003/pairs_v2/developmental_null_distribution.tsv"
)

OUT_TABLE.parent.mkdir(
    parents=True,
    exist_ok=True
)


SEED = 42
N_PERMUTATIONS = 2000
N_PAIRS_PER_RELATION = 3000

rng = np.random.default_rng(SEED)

AGES = ["P2", "P12", "P22"]

NEURONAL_CLASSES = [
    "GABAergic_lineage",
    "GLUergic_lineage",
]


# ============================================================
# Load
# ============================================================

df = pd.read_csv(INPUT, sep="\t")


# ============================================================
# Standardize within age × cell class
# ============================================================

BASE_SCORES = [
    "glycolysis_score",
    "lactate_transport_score",
    "astro_glutamate_uptake_score",
    "glutamine_synthesis_score",
    "neuronal_glutamine_use_score",
    "tca_cycle_score",
]


for score in BASE_SCORES:

    zcol = score.replace(
        "_score",
        "_z"
    )

    acol = score.replace(
        "_score",
        "_activity"
    )

    df[zcol] = (
        df.groupby(
            ["age", "cell_class"]
        )[score]
        .transform(
            lambda x:
            (x - x.mean()) / x.std(ddof=0)
            if x.std(ddof=0) > 0
            else 0.0
        )
    )

    df[acol] = np.maximum(
        df[zcol],
        0.0
    )


# ============================================================
# Compatibility
# ============================================================

def geometric(a, b):

    return np.sqrt(
        np.maximum(a, 0)
        *
        np.maximum(b, 0)
    )


def sample_compatibility(
    astro_age,
    neuronal_age,
    neuronal_class,
    n_pairs
):

    astro = df[
        (df["age"] == astro_age)
        &
        (df["cell_class"] == "Astrocyte")
    ]

    neuron = df[
        (df["age"] == neuronal_age)
        &
        (df["cell_class"] == neuronal_class)
    ]

    ai = rng.integers(
        0,
        len(astro),
        n_pairs
    )

    ni = rng.integers(
        0,
        len(neuron),
        n_pairs
    )

    a = astro.iloc[ai]
    n = neuron.iloc[ni]

    glutamate = geometric(
        a[
            "astro_glutamate_uptake_activity"
        ].to_numpy(),

        n[
            "neuronal_glutamine_use_activity"
        ].to_numpy()
    )

    glutamine = geometric(
        a[
            "glutamine_synthesis_activity"
        ].to_numpy(),

        n[
            "neuronal_glutamine_use_activity"
        ].to_numpy()
    )

    lactate = geometric(
        a[
            "lactate_transport_activity"
        ].to_numpy(),

        n[
            "lactate_transport_activity"
        ].to_numpy()
    )

    energy = geometric(
        a[
            "glycolysis_activity"
        ].to_numpy(),

        n[
            "tca_cycle_activity"
        ].to_numpy()
    )

    overall = (
        glutamate
        + glutamine
        + lactate
        + energy
    ) / 4

    return overall.mean()


# ============================================================
# Observed matched-age statistic
# ============================================================

observed_values = []

for age in AGES:

    for neuronal_class in NEURONAL_CLASSES:

        value = sample_compatibility(
            astro_age=age,
            neuronal_age=age,
            neuronal_class=neuronal_class,
            n_pairs=N_PAIRS_PER_RELATION
        )

        observed_values.append(value)


observed_statistic = np.mean(
    observed_values
)

print(
    "Observed matched-age statistic:",
    observed_statistic
)


# ============================================================
# Null distribution
#
# For every astro age, assign a neuronal age independently.
# The matched developmental structure is therefore broken.
# ============================================================

null_statistics = []


for permutation in range(
    N_PERMUTATIONS
):

    values = []

    for astro_age in AGES:

        possible_ages = [
            age
            for age in AGES
            if age != astro_age
        ]

        for neuronal_class in NEURONAL_CLASSES:

            random_neuronal_age = rng.choice(
                possible_ages
            )

            value = sample_compatibility(
                astro_age=astro_age,
                neuronal_age=random_neuronal_age,
                neuronal_class=neuronal_class,
                n_pairs=N_PAIRS_PER_RELATION
            )

            values.append(value)

    null_statistics.append(
        np.mean(values)
    )


null_statistics = np.asarray(
    null_statistics
)


# ============================================================
# Effect
# ============================================================

null_mean = null_statistics.mean()
null_sd = null_statistics.std(ddof=1)

difference = (
    observed_statistic
    -
    null_mean
)

standardized_effect = (
    difference / null_sd
    if null_sd > 0
    else np.nan
)


# Upper-tail empirical probability
empirical_p_upper = (
    1
    +
    np.sum(
        null_statistics
        >= observed_statistic
    )
) / (
    N_PERMUTATIONS
    + 1
)


# Two-sided empirical probability
distance_observed = abs(
    observed_statistic
    -
    null_mean
)

distance_null = abs(
    null_statistics
    -
    null_mean
)

empirical_p_two_sided = (
    1
    +
    np.sum(
        distance_null
        >= distance_observed
    )
) / (
    N_PERMUTATIONS
    + 1
)


# ============================================================
# Null quantiles
# ============================================================

q025, q50, q975 = np.quantile(
    null_statistics,
    [0.025, 0.5, 0.975]
)


result = pd.DataFrame({
    "observed_matched": [
        observed_statistic
    ],

    "null_mean": [
        null_mean
    ],

    "difference": [
        difference
    ],

    "null_sd": [
        null_sd
    ],

    "standardized_effect": [
        standardized_effect
    ],

    "null_q025": [
        q025
    ],

    "null_median": [
        q50
    ],

    "null_q975": [
        q975
    ],

    "empirical_p_upper": [
        empirical_p_upper
    ],

    "empirical_p_two_sided": [
        empirical_p_two_sided
    ],

    "n_permutations": [
        N_PERMUTATIONS
    ],
})


result.to_csv(
    OUT_TABLE,
    sep="\t",
    index=False
)


pd.DataFrame({
    "null_statistic":
        null_statistics
}).to_csv(
    OUT_NULL,
    sep="\t",
    index=False
)


print("\nNull-model result:\n")

print(
    result.to_string(
        index=False
    )
)

print(
    "\nCAUTION:"
    "\nThis is an exploratory developmental-state"
    "\npermutation analysis."
    "\nIt is not a biological-replicate-level"
    "\nsignificance test."
)

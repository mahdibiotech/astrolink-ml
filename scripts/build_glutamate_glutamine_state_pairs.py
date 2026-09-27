#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


INPUT = Path(
    "data/processed/GSE186003/"
    "mechanistic_features_v3.tsv"
)

OUTPUT_STATES = Path(
    "results/tables/GSE186003/"
    "glutamate_glutamine_state_components.tsv"
)

OUTPUT_PAIRS = Path(
    "results/tables/GSE186003/"
    "glutamate_glutamine_matched_state_pairs.tsv"
)

OUTPUT_STATES.parent.mkdir(
    parents=True,
    exist_ok=True
)


df = pd.read_csv(
    INPUT,
    sep="\t"
)


# ============================================================
# Cell-level components
# ============================================================

df["astro_glu_gln_component"] = (
    df[
        [
            "Slc1a2",
            "Slc1a3",
            "Glul",
        ]
    ]
    .mean(axis=1)
)

df["neuronal_glutamine_component"] = (
    df["Gls"]
)


# ============================================================
# State-level summaries
#
# Median = primary robust summary
# Mean also retained for transparency
# ============================================================

state = (
    df.groupby(
        [
            "age",
            "cell_class",
        ],
        as_index=False
    )
    .agg(
        n_cells=(
            "cell_id",
            "size"
        ),

        astro_component_median=(
            "astro_glu_gln_component",
            "median"
        ),

        astro_component_mean=(
            "astro_glu_gln_component",
            "mean"
        ),

        neuronal_component_median=(
            "neuronal_glutamine_component",
            "median"
        ),

        neuronal_component_mean=(
            "neuronal_glutamine_component",
            "mean"
        ),
    )
)


state.to_csv(
    OUTPUT_STATES,
    sep="\t",
    index=False
)


# ============================================================
# Matched-age astro-neuronal state pairs
# ============================================================

rows = []

for age in [
    "P2",
    "P12",
    "P22",
]:

    astro = state[
        (
            state["age"] == age
        )
        &
        (
            state["cell_class"]
            == "Astrocyte"
        )
    ]

    if len(astro) != 1:
        raise ValueError(
            f"Expected one astro state for {age}"
        )

    astro = astro.iloc[0]


    for neuronal_class in [
        "GABAergic_lineage",
        "GLUergic_lineage",
    ]:

        neuron = state[
            (
                state["age"] == age
            )
            &
            (
                state["cell_class"]
                == neuronal_class
            )
        ]

        if len(neuron) != 1:
            raise ValueError(
                f"Missing neuronal state: "
                f"{age} {neuronal_class}"
            )

        neuron = neuron.iloc[0]


        rows.append({

            "age":
                age,

            "neuronal_class":
                neuronal_class,

            "n_astro_cells":
                int(
                    astro["n_cells"]
                ),

            "n_neuronal_cells":
                int(
                    neuron["n_cells"]
                ),

            "astro_glu_gln_median":
                astro[
                    "astro_component_median"
                ],

            "astro_glu_gln_mean":
                astro[
                    "astro_component_mean"
                ],

            "neuronal_Gls_median":
                neuron[
                    "neuronal_component_median"
                ],

            "neuronal_Gls_mean":
                neuron[
                    "neuronal_component_mean"
                ],
        })


pairs = pd.DataFrame(
    rows
)

pairs.to_csv(
    OUTPUT_PAIRS,
    sep="\t",
    index=False
)


print("\n========================================")
print("STATE COMPONENTS")
print("========================================\n")

print(
    state.to_string(
        index=False
    )
)


print("\n========================================")
print("MATCHED-AGE STATE PAIRS")
print("========================================\n")

print(
    pairs.to_string(
        index=False
    )
)


print("\nSaved:")
print(OUTPUT_STATES)
print(OUTPUT_PAIRS)

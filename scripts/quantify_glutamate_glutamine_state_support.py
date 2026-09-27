#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


INPUT = Path(
    "data/processed/GSE186003/"
    "mechanistic_features_v3.tsv"
)

OUTPUT_STATES = Path(
    "results/tables/GSE186003/"
    "glutamate_glutamine_state_support.tsv"
)

OUTPUT_PAIRS = Path(
    "results/tables/GSE186003/"
    "glutamate_glutamine_pair_support.tsv"
)

OUTPUT_STATES.parent.mkdir(
    parents=True,
    exist_ok=True
)


ASTRO_GENES = [
    "Slc1a2",
    "Slc1a3",
    "Glul",
]

NEURONAL_GENE = "Gls"


df = pd.read_csv(
    INPUT,
    sep="\t"
)


rows = []


for (age, cell_class), group in df.groupby(
    ["age", "cell_class"]
):

    # ----------------------------------------
    # Astrocytic component
    # ----------------------------------------

    astro_expression = (
        group[ASTRO_GENES]
        .mean(axis=1)
    )

    astro_detection_fraction = (
        group[ASTRO_GENES]
        .gt(0)
        .mean(axis=1)
    )


    # ----------------------------------------
    # Neuronal Gls component
    # ----------------------------------------

    gls = group[NEURONAL_GENE]


    rows.append({

        "age":
            age,

        "cell_class":
            cell_class,

        "n_cells":
            len(group),

        "astro_component_mean":
            astro_expression.mean(),

        "astro_component_median":
            astro_expression.median(),

        "astro_component_detection_mean":
            astro_detection_fraction.mean(),

        "astro_all3_detected_pct":
            100 * (
                group[ASTRO_GENES]
                .gt(0)
                .all(axis=1)
            ).mean(),

        "Slc1a2_detection_pct":
            100 * (
                group["Slc1a2"] > 0
            ).mean(),

        "Slc1a3_detection_pct":
            100 * (
                group["Slc1a3"] > 0
            ).mean(),

        "Glul_detection_pct":
            100 * (
                group["Glul"] > 0
            ).mean(),

        "Gls_mean":
            gls.mean(),

        "Gls_median":
            gls.median(),

        "Gls_detection_pct":
            100 * (
                gls > 0
            ).mean(),
    })


states = pd.DataFrame(
    rows
)

states.to_csv(
    OUTPUT_STATES,
    sep="\t",
    index=False
)


# ============================================================
# Matched-age astro ↔ neuronal states
# ============================================================

pair_rows = []


for age in [
    "P2",
    "P12",
    "P22",
]:

    astro = states[
        (states["age"] == age)
        &
        (
            states["cell_class"]
            == "Astrocyte"
        )
    ].iloc[0]


    for neuronal_class in [
        "GABAergic_lineage",
        "GLUergic_lineage",
    ]:

        neuron = states[
            (states["age"] == age)
            &
            (
                states["cell_class"]
                == neuronal_class
            )
        ].iloc[0]


        pair_rows.append({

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

            "astro_expression_mean":
                astro[
                    "astro_component_mean"
                ],

            "astro_all3_detected_pct":
                astro[
                    "astro_all3_detected_pct"
                ],

            "neuronal_Gls_mean":
                neuron[
                    "Gls_mean"
                ],

            "neuronal_Gls_detection_pct":
                neuron[
                    "Gls_detection_pct"
                ],
        })


pairs = pd.DataFrame(
    pair_rows
)


pairs.to_csv(
    OUTPUT_PAIRS,
    sep="\t",
    index=False
)


print("\n========================================")
print("STATE SUPPORT")
print("========================================\n")

print(
    states.to_string(
        index=False
    )
)


print("\n========================================")
print("MATCHED-AGE SUPPORT")
print("========================================\n")

print(
    pairs.to_string(
        index=False
    )
)


print("\nSaved:")
print(OUTPUT_STATES)
print(OUTPUT_PAIRS)

#!/usr/bin/env python3

from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt


INPUT = Path(
    "results/tables/GSE186003/"
    "glutamate_glutamine_complementarity.tsv"
)

OUTPUT_DIR = Path(
    "results/figures/GSE186003"
)

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)


df = pd.read_csv(
    INPUT,
    sep="\t"
)


df["label"] = (
    df["age"]
    + " – "
    + df["neuronal_class"]
    .str.replace(
        "_lineage",
        "",
        regex=False
    )
)


# ============================================================
# Complementarity ranking
# ============================================================

plot_df = df.sort_values(
    "complementarity_index"
)


fig, ax = plt.subplots(
    figsize=(8, 5)
)

ax.barh(
    plot_df["label"],
    plot_df["complementarity_index"]
)

ax.set_xlabel(
    "Relative glutamate–glutamine complementarity index"
)

ax.set_ylabel(
    "Matched developmental state"
)

ax.set_title(
    "Astrocyte–neuronal-lineage transcriptomic complementarity"
)

ax.set_xlim(
    0,
    1.05
)

fig.tight_layout()

fig.savefig(
    OUTPUT_DIR /
    "glutamate_glutamine_complementarity.png",
    dpi=300,
    bbox_inches="tight"
)

fig.savefig(
    OUTPUT_DIR /
    "glutamate_glutamine_complementarity.pdf",
    bbox_inches="tight"
)

plt.close(fig)


# ============================================================
# Two-component state map
# ============================================================

fig, ax = plt.subplots(
    figsize=(7, 6)
)

for _, row in df.iterrows():

    ax.scatter(
        row["astro_support_relative"],
        row["neuronal_support_relative"],
        s=90
    )

    ax.annotate(
        row["label"],
        (
            row["astro_support_relative"],
            row["neuronal_support_relative"]
        ),
        xytext=(5, 5),
        textcoords="offset points"
    )


ax.set_xlabel(
    "Relative astrocytic glutamate-uptake / glutamine-synthesis support"
)

ax.set_ylabel(
    "Relative neuronal glutamine-utilization support"
)

ax.set_title(
    "Two-component metabolic state map"
)

ax.set_xlim(
    0,
    1.08
)

ax.set_ylim(
    0,
    1.08
)

fig.tight_layout()

fig.savefig(
    OUTPUT_DIR /
    "glutamate_glutamine_state_map.png",
    dpi=300,
    bbox_inches="tight"
)

fig.savefig(
    OUTPUT_DIR /
    "glutamate_glutamine_state_map.pdf",
    bbox_inches="tight"
)

plt.close(fig)


print("Saved:")
print(
    OUTPUT_DIR /
    "glutamate_glutamine_complementarity.png"
)
print(
    OUTPUT_DIR /
    "glutamate_glutamine_state_map.png"
)

#!/usr/bin/env python3

from pathlib import Path

import numpy as np
import pandas as pd


INPUT = Path(
    "results/tables/GSE186003/"
    "glutamate_glutamine_pair_support.tsv"
)

OUTPUT = Path(
    "results/tables/GSE186003/"
    "glutamate_glutamine_complementarity.tsv"
)

OUTPUT.parent.mkdir(
    parents=True,
    exist_ok=True
)


df = pd.read_csv(
    INPUT,
    sep="\t"
)


# ============================================================
# Raw state support
# ============================================================

df["astro_detection_fraction"] = (
    df["astro_all3_detected_pct"] / 100
)

df["neuronal_detection_fraction"] = (
    df["neuronal_Gls_detection_pct"] / 100
)


df["astro_support_raw"] = (
    df["astro_expression_mean"]
    *
    df["astro_detection_fraction"]
)

df["neuronal_support_raw"] = (
    df["neuronal_Gls_mean"]
    *
    df["neuronal_detection_fraction"]
)


# ============================================================
# Relative normalization
# ============================================================

df["astro_support_relative"] = (
    df["astro_support_raw"]
    /
    df["astro_support_raw"].max()
)

df["neuronal_support_relative"] = (
    df["neuronal_support_raw"]
    /
    df["neuronal_support_raw"].max()
)


# ============================================================
# Complementarity index
#
# Geometric mean:
# high only when BOTH components are represented.
# ============================================================

df["complementarity_index"] = np.sqrt(
    df["astro_support_relative"]
    *
    df["neuronal_support_relative"]
)


# ============================================================
# Ranking
# ============================================================

df["complementarity_rank"] = (
    df["complementarity_index"]
    .rank(
        ascending=False,
        method="min"
    )
    .astype(int)
)


df = df.sort_values(
    "complementarity_index",
    ascending=False
)


df.to_csv(
    OUTPUT,
    sep="\t",
    index=False
)


print("\n========================================")
print("GLUTAMATE–GLUTAMINE COMPLEMENTARITY")
print("========================================\n")

print(
    df[
        [
            "age",
            "neuronal_class",
            "astro_support_raw",
            "neuronal_support_raw",
            "astro_support_relative",
            "neuronal_support_relative",
            "complementarity_index",
            "complementarity_rank",
        ]
    ].to_string(
        index=False
    )
)

print("\nSaved:")
print(OUTPUT)

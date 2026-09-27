#!/usr/bin/env python3

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


# ============================================================
# AstroLink-ML — final scientific summary figure
# ============================================================

OUTDIR = Path("results/final")
OUTDIR.mkdir(parents=True, exist_ok=True)

COMP_FILE = Path(
    "results/tables/GSE186003/"
    "glutamate_glutamine_complementarity.tsv"
)

PERT_FILE = Path(
    "results/tables/GSE154208/"
    "astro_ucell_cno_vs_control_summary.tsv"
)


# ============================================================
# Load data
# ============================================================

comp = pd.read_csv(
    COMP_FILE,
    sep="\t"
)

pert = pd.read_csv(
    PERT_FILE,
    sep="\t"
)


# ============================================================
# Fixed validated metrics from final results
# ============================================================

holdout = pd.DataFrame(
    {
        "age": ["P2", "P12", "P22"],
        "balanced_accuracy": [
            0.887725,
            0.740508,
            0.829769,
        ],
    }
)

null_df = pd.DataFrame(
    {
        "group": [
            "Matched-null\nmedian",
            "Observed\npathways",
        ],
        "balanced_accuracy": [
            0.753540,
            0.829769,
        ],
    }
)


# ============================================================
# Complementarity labels
# ============================================================

comp["label"] = (
    comp["age"]
    + " "
    + comp["neuronal_class"]
    .str.replace(
        "_lineage",
        "",
        regex=False,
    )
)

comp = comp.sort_values(
    "complementarity_index",
    ascending=True,
)


# ============================================================
# Perturbation robustness
#
# One row per pathway because robustness columns are repeated
# across the three gating definitions.
# ============================================================

pert_robust = (
    pert[
        [
            "pathway",
            "median_relative_delta_pct",
            "same_direction_all_gates",
        ]
    ]
    .drop_duplicates()
    .sort_values(
        "median_relative_delta_pct"
    )
)


# Friendly labels
pretty = {
    "glutamate_glutamine_metabolism":
        "Glutamate-glutamine",

    "glycolysis":
        "Glycolysis",

    "lactate_metabolism":
        "Lactate metabolism",

    "monocarboxylate_transport":
        "Monocarboxylate transport",

    "oxidative_phosphorylation":
        "Oxidative phosphorylation",

    "tca_cycle":
        "TCA cycle",
}

pert_robust["label"] = (
    pert_robust["pathway"]
    .map(pretty)
    .fillna(
        pert_robust["pathway"]
    )
)


# ============================================================
# Figure
# ============================================================

fig, axes = plt.subplots(
    2,
    2,
    figsize=(14, 10),
)

ax1, ax2, ax3, ax4 = axes.flatten()


# ------------------------------------------------------------
# A — leave-one-age-out robustness
# ------------------------------------------------------------

ax1.bar(
    holdout["age"],
    holdout["balanced_accuracy"],
)

ax1.set_ylim(
    0,
    1
)

ax1.set_ylabel(
    "Balanced accuracy"
)

ax1.set_title(
    "A. Cross-age pathway-state discrimination"
)

ax1.axhline(
    1 / 3,
    linestyle="--",
    linewidth=1,
)

for i, value in enumerate(
    holdout["balanced_accuracy"]
):
    ax1.text(
        i,
        value + 0.025,
        f"{value:.3f}",
        ha="center",
    )


# ------------------------------------------------------------
# B — matched pathway null
# ------------------------------------------------------------

ax2.bar(
    null_df["group"],
    null_df["balanced_accuracy"],
)

ax2.set_ylim(
    0,
    1
)

ax2.set_ylabel(
    "Balanced accuracy"
)

ax2.set_title(
    "B. Detection/expression-matched pathway null"
)

for i, value in enumerate(
    null_df["balanced_accuracy"]
):
    ax2.text(
        i,
        value + 0.025,
        f"{value:.3f}",
        ha="center",
    )

ax2.text(
    0.5,
    0.57,
    "empirical p = 0.0796",
    ha="center",
)


# ------------------------------------------------------------
# C — glutamate/glutamine complementarity
# ------------------------------------------------------------

ax3.barh(
    comp["label"],
    comp["complementarity_index"],
)

ax3.set_xlim(
    0,
    1.05
)

ax3.set_xlabel(
    "Relative complementarity index"
)

ax3.set_title(
    "C. State-level glutamate-glutamine complementarity"
)


# ------------------------------------------------------------
# D — external perturbation
# ------------------------------------------------------------

ax4.axvline(
    0,
    linestyle="--",
    linewidth=1,
)

ax4.barh(
    pert_robust["label"],
    pert_robust[
        "median_relative_delta_pct"
    ],
)

ax4.set_xlabel(
    "Median CNO - control difference across gates (%)"
)

ax4.set_title(
    "D. Independent astrocyte-activation dataset"
)


# Mark pathways whose direction was not stable
for y, (_, row) in enumerate(
    pert_robust.iterrows()
):

    if not bool(
        row["same_direction_all_gates"]
    ):

        ax4.text(
            row[
                "median_relative_delta_pct"
            ],
            y,
            "  direction not stable",
            va="center",
            fontsize=8,
        )


# ============================================================
# Global title
# ============================================================

fig.suptitle(
    "AstroLink-ML: pathway-aware analysis of astrocytic "
    "and neuronal metabolic states",
    fontsize=16,
)

fig.tight_layout(
    rect=[
        0,
        0,
        1,
        0.96,
    ]
)


# ============================================================
# Save
# ============================================================

png_file = (
    OUTDIR /
    "astrolink_ml_scientific_summary.png"
)

pdf_file = (
    OUTDIR /
    "astrolink_ml_scientific_summary.pdf"
)

fig.savefig(
    png_file,
    dpi=300,
    bbox_inches="tight",
)

fig.savefig(
    pdf_file,
    bbox_inches="tight",
)

plt.close(fig)

print("Saved:")
print(png_file)
print(pdf_file)

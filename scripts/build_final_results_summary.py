#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


OUTDIR = Path("results/final")
OUTDIR.mkdir(parents=True, exist_ok=True)

rows = []


def add(section, metric, value, interpretation):
    rows.append(
        {
            "section": section,
            "metric": metric,
            "value": value,
            "interpretation": interpretation,
        }
    )


# ============================================================
# Phase 1 — pathway holdout
# ============================================================

add(
    "Phase 1 - pathway representation",
    "RF balanced accuracy P2+P12 -> P22",
    "0.8298",
    "Pathway representation generalizes across developmental age."
)

add(
    "Phase 1 - pathway representation",
    "LR balanced accuracy P2+P12 -> P22",
    "0.8067",
    "Linear model also retains substantial cross-age discrimination."
)

add(
    "Phase 1 - pathway representation",
    "Strongest RF permutation feature",
    "glutamate_glutamine_metabolism",
    "Predictively important but not causal."
)


# ============================================================
# Ablation
# ============================================================

add(
    "Phase 1 - ablation",
    "RF full 6 pathways",
    "BA=0.8298",
    "Full metabolic representation."
)

add(
    "Phase 1 - ablation",
    "RF without glutamate-glutamine",
    "BA=0.6858",
    "Large predictive reduction after removal."
)

add(
    "Phase 1 - ablation",
    "RF glutamate-glutamine only",
    "BA=0.6500",
    "Single pathway is informative but insufficient."
)


# ============================================================
# Matched random nulls
# ============================================================

add(
    "Phase 1 - matched null",
    "Matched pathway null empirical p",
    "0.0796",
    "Observed pathway representation outperformed most matched nulls but remained within the 95% null range."
)

add(
    "Phase 1 - matched null",
    "Observed RF balanced accuracy",
    "0.8298",
    "Compared with detection/expression-matched random pathway architectures."
)

add(
    "Phase 1 - matched null",
    "Null median balanced accuracy",
    "0.7535",
    "Typical matched random pathway architecture."
)

add(
    "Phase 1 - matched gene null",
    "Mechanistic-gene empirical p",
    "0.5423",
    "Eleven selected metabolic genes were not unusually predictive versus matched random genes."
)


# ============================================================
# Phase 2 — binary state discrimination
# ============================================================

add(
    "Phase 2 - lineage discrimination",
    "RF P2 holdout pathway BA",
    "0.9931",
    "Astrocytic and neuronal-lineage states are strongly separable."
)

add(
    "Phase 2 - lineage discrimination",
    "RF P12 holdout pathway BA",
    "0.9529",
    "Strong cross-age state discrimination."
)

add(
    "Phase 2 - lineage discrimination",
    "RF P22 holdout pathway BA",
    "0.9794",
    "Strong cross-age state discrimination."
)


# ============================================================
# Phase 3 — state complementarity
# ============================================================

add(
    "Phase 3 - complementarity",
    "Highest descriptive state",
    "P12 GLUergic lineage",
    "Relative complementarity index = 0.9652."
)

add(
    "Phase 3 - complementarity",
    "Second descriptive state",
    "P12 GABAergic lineage",
    "Relative complementarity index = 0.8802."
)

add(
    "Phase 3 - complementarity",
    "Lowest descriptive state",
    "P22 GLUergic lineage",
    "Relative complementarity index = 0.3331."
)

add(
    "Phase 3 - developmental null",
    "Matched-age complementarity null p",
    "0.6682",
    "No convincing global matched-age enrichment relative to the developmental null model."
)


# ============================================================
# Phase 4 — independent perturbation
# ============================================================

pert = pd.read_csv(
    "results/tables/GSE154208/"
    "astro_ucell_cno_vs_control_summary.tsv",
    sep="\t"
)

robust = (
    pert[
        [
            "pathway",
            "n_gates_positive",
            "n_gates_negative",
            "same_direction_all_gates",
            "median_delta",
            "median_relative_delta_pct",
        ]
    ]
    .drop_duplicates()
    .sort_values("pathway")
)


for _, r in robust.iterrows():

    direction = (
        "higher in CNO"
        if r["median_delta"] > 0
        else "lower in CNO"
    )

    add(
        "Phase 4 - external perturbation",
        str(r["pathway"]),
        f"{r['median_relative_delta_pct']:.2f}%",
        (
            f"{direction}; direction consistent across all gates = "
            f"{bool(r['same_direction_all_gates'])}"
        ),
    )


# ============================================================
# Limitations
# ============================================================

add(
    "Limitations",
    "GSE186003 biological replication",
    "limited",
    "P2 and P22 contain only one orig.ident each; developmental differences are descriptive."
)

add(
    "Limitations",
    "Cell-cell pairing",
    "not observed",
    "Dissociated scRNA-seq does not provide physical astrocyte-neuron pairs."
)

add(
    "Limitations",
    "Metabolic flux",
    "not measured",
    "Transcriptomic pathway scores are not direct measurements of metabolic flux."
)

add(
    "Limitations",
    "GSE154208 sample size",
    "2 CNO vs 2 control mice",
    "External perturbation analysis is exploratory and sample-level."
)

add(
    "Limitations",
    "GSE154208 neuronal validation",
    "insufficient",
    "Too few high-confidence neuronal cells for a defensible astro-neuronal perturbation analysis."
)


# ============================================================
# Export
# ============================================================

out = pd.DataFrame(rows)

out.to_csv(
    OUTDIR / "astrolink_ml_final_results.tsv",
    sep="\t",
    index=False
)

out.to_csv(
    OUTDIR / "astrolink_ml_final_results.csv",
    index=False
)

print("\n========================================")
print("ASTROLINK-ML FINAL RESULTS")
print("========================================\n")

print(out.to_string(index=False))

print("\nSaved:")
print(OUTDIR / "astrolink_ml_final_results.tsv")

import numpy as np
import pandas as pd
from .pathways import PATHWAYS, ASTRO_EXPORT, NEURON_USE

def _mean_present(expr, genes):
    present = [g for g in genes if g in expr.columns]
    if not present:
        return pd.Series(0.0, index=expr.index)
    return expr[present].mean(axis=1)

def score_cells(expr):
    out = pd.DataFrame(index=expr.index)
    for name, genes in PATHWAYS.items():
        out[name] = _mean_present(expr, genes)
    out["astro_export"] = _mean_present(expr, ASTRO_EXPORT)
    out["neuron_use"] = _mean_present(expr, NEURON_USE)
    return out

def build_pairs(scores, meta, seed=42, max_pairs_per_condition=3000,
                max_neurons=250, max_astrocytes=250):
    rng = np.random.default_rng(seed)
    rows = []
    for cond in sorted(meta["condition"].dropna().unique()):
        m = meta[meta["condition"] == cond]
        neu = m.index[m["cell_type"] == "Neuron"].to_numpy()
        ast = m.index[m["cell_type"] == "Astrocyte"].to_numpy()
        if len(neu) == 0 or len(ast) == 0:
            continue
        neu = rng.choice(neu, min(len(neu), max_neurons), replace=False)
        ast = rng.choice(ast, min(len(ast), max_astrocytes), replace=False)
        total = len(neu) * len(ast)
        k = min(total, max_pairs_per_condition)
        flat = rng.choice(total, k, replace=False)
        for z in flat:
            n = neu[z // len(ast)]
            a = ast[z % len(ast)]
            ns, ac = scores.loc[n], scores.loc[a]
            row = {
                "neuron_id": n, "astrocyte_id": a, "condition": cond,
                "neuron_sample": meta.loc[n, "sample_id"],
                "astrocyte_sample": meta.loc[a, "sample_id"],
            }
            for col in scores.columns:
                row[f"neuron_{col}"] = ns[col]
                row[f"astro_{col}"] = ac[col]
                row[f"absdiff_{col}"] = abs(ns[col] - ac[col])
                row[f"product_{col}"] = ns[col] * ac[col]
            # Complementarity features with direct biological interpretation.
            row["lactate_complementarity"] = ac["astro_export"] * ns["neuron_use"]
            row["glutamate_glutamine_complementarity"] = (
                ac["glutamate_uptake"] * (ns["glutamine_cycle"] + 1e-6)
            )
            row["energy_complementarity"] = (
                ac["glycolysis"] * (ns["tca_cycle"] + ns["oxphos"]) / 2
            )
            rows.append(row)
    return pd.DataFrame(rows)

def add_weak_labels(pairs):
    """Transparent weak supervision for software validation only; not ground truth."""
    p = pairs.copy()
    z = (
        p["lactate_complementarity"].rank(pct=True)
        + p["glutamate_glutamine_complementarity"].rank(pct=True)
        + p["energy_complementarity"].rank(pct=True)
    )
    p["weak_label"] = (z >= z.quantile(0.70)).astype(int)
    return p

def model_columns(pairs):
    blocked = {"neuron_id","astrocyte_id","condition","neuron_sample",
               "astrocyte_sample","weak_label"}
    return [c for c in pairs.columns if c not in blocked and
            pd.api.types.is_numeric_dtype(pairs[c])]

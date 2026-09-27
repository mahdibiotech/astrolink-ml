from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import networkx as nx
from sklearn.inspection import permutation_importance

def summarize_conditions(scored):
    return (scored.groupby("condition")["coupling_score"]
            .agg(["count","mean","median","std"]).reset_index())

def export_network(scored, quantile=.98):
    cutoff = scored["coupling_score"].quantile(quantile)
    edges = scored.loc[scored["coupling_score"] >= cutoff,
                       ["neuron_id","astrocyte_id","condition","coupling_score"]].copy()
    edges["source"] = edges["neuron_id"]
    edges["target"] = edges["astrocyte_id"]
    return edges[["source","target","condition","coupling_score"]]

def make_plots(metrics, scored, model, X, y, outdir="results/figures", seed=42):
    out = Path(outdir); out.mkdir(parents=True, exist_ok=True)

    # Model metric overview (held-out metrics)
    fig, ax = plt.subplots(figsize=(6,4))
    x = np.arange(len(metrics))
    ax.plot(x, metrics["AUROC"], marker="o", label="AUROC")
    ax.plot(x, metrics["AUPRC"], marker="o", label="AUPRC")
    ax.set_xticks(x, metrics["model"], rotation=15)
    ax.set_ylim(0,1.05); ax.set_ylabel("score"); ax.legend(); fig.tight_layout()
    fig.savefig(out/"model_metrics.png", dpi=180); plt.close(fig)

    # Condition score distribution
    fig, ax = plt.subplots(figsize=(6,4))
    for cond, df in scored.groupby("condition"):
        ax.hist(df["coupling_score"], bins=30, alpha=.45, density=True, label=str(cond))
    ax.set_xlabel("predicted coupling score"); ax.set_ylabel("density"); ax.legend()
    fig.tight_layout(); fig.savefig(out/"condition_shift.png", dpi=180); plt.close(fig)

    # Permutation importance on a bounded sample.
    n = min(len(X), 3000)
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(X), n, replace=False)
    pi = permutation_importance(model, X.iloc[idx], y.iloc[idx], n_repeats=5,
                                random_state=seed, scoring="average_precision")
    imp = pd.Series(pi.importances_mean, index=X.columns).sort_values().tail(15)
    fig, ax = plt.subplots(figsize=(8,6))
    ax.barh(imp.index, imp.values)
    ax.set_xlabel("permutation importance (Δ AUPRC)")
    fig.tight_layout(); fig.savefig(out/"feature_importance.png", dpi=180); plt.close(fig)

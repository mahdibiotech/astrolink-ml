from pathlib import Path
import argparse, sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.real_data import load_and_prepare_h5ad, pathway_expression_frame
from src.pathways import PATHWAYS, ASTRO_EXPORT, NEURON_USE
from src.features import score_cells, build_pairs, add_weak_labels
from src.modeling import train_models
from src.evaluation import summarize_conditions, export_network

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--cell-type-col", required=True)
    ap.add_argument("--condition-col", required=True)
    ap.add_argument("--sample-col", default="sample_id")
    ap.add_argument("--neuron-label", action="append", default=["Neuron"])
    ap.add_argument("--astro-label", action="append", default=["Astrocyte"])
    args = ap.parse_args()

    adata, meta = load_and_prepare_h5ad(
        args.input, args.cell_type_col, args.condition_col, args.sample_col)
    # Explicit harmonization; inspect your source annotation before running.
    meta["cell_type"] = meta["cell_type"].astype(str)
    meta.loc[meta["cell_type"].isin(args.neuron_label), "cell_type"] = "Neuron"
    meta.loc[meta["cell_type"].isin(args.astro_label), "cell_type"] = "Astrocyte"
    keep = meta["cell_type"].isin(["Neuron","Astrocyte"])
    adata = adata[keep].copy(); meta = meta.loc[keep].copy()

    genes = sorted(set(sum(PATHWAYS.values(), []) + ASTRO_EXPORT + NEURON_USE))
    expr = pathway_expression_frame(adata, genes)
    scores = score_cells(expr)
    pairs = add_weak_labels(build_pairs(scores, meta))
    metrics, scored, _, _ = train_models(pairs, ROOT/"results")

    t = ROOT/"results"/"tables"; t.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(t/"model_metrics.tsv", sep="\t", index=False)
    scored.to_csv(t/"pair_predictions.tsv", sep="\t", index=False)
    summarize_conditions(scored).to_csv(t/"condition_summary.tsv", sep="\t", index=False)
    export_network(scored).to_csv(t/"network_edges.tsv", sep="\t", index=False)
    print(metrics.to_string(index=False))

if __name__ == "__main__":
    main()

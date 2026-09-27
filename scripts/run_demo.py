from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.demo_data import make_demo
from src.features import score_cells, build_pairs, add_weak_labels, model_columns
from src.modeling import train_models
from src.evaluation import summarize_conditions, export_network, make_plots

def main():
    out = ROOT/"results"
    (out/"tables").mkdir(parents=True, exist_ok=True)
    expr, meta = make_demo(seed=42)
    scores = score_cells(expr)
    pairs = add_weak_labels(build_pairs(scores, meta, seed=42))
    metrics, scored, model, cols = train_models(pairs, outdir=out, seed=42)

    metrics.to_csv(out/"tables"/"model_metrics.tsv", sep="\t", index=False)
    scored.to_csv(out/"tables"/"pair_predictions.tsv", sep="\t", index=False)
    summarize_conditions(scored).to_csv(out/"tables"/"condition_summary.tsv", sep="\t", index=False)
    export_network(scored).to_csv(out/"tables"/"network_edges.tsv", sep="\t", index=False)
    make_plots(metrics, scored, model, scored[cols], scored["weak_label"],
               outdir=out/"figures")
    print(metrics.to_string(index=False))
    print(f"\nDone. Results: {out}")

if __name__ == "__main__":
    main()

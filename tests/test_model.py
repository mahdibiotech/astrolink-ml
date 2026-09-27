from src.demo_data import make_demo
from src.features import score_cells, build_pairs, add_weak_labels
from src.modeling import train_models

def test_models(tmp_path):
    expr, meta = make_demo(seed=2, n_cells=300)
    p = add_weak_labels(build_pairs(score_cells(expr), meta, seed=2,
                                    max_pairs_per_condition=700))
    metrics, scored, _, _ = train_models(p, tmp_path, seed=2)
    assert {"AUROC","AUPRC","Brier"} <= set(metrics.columns)
    assert scored["coupling_score"].between(0,1).all()

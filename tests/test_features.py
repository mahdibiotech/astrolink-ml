from src.demo_data import make_demo
from src.features import score_cells, build_pairs, add_weak_labels

def test_pair_pipeline():
    expr, meta = make_demo(seed=1, n_cells=250)
    s = score_cells(expr)
    p = add_weak_labels(build_pairs(s, meta, seed=1, max_pairs_per_condition=500))
    assert len(p) > 0
    assert {"lactate_complementarity","weak_label","condition"} <= set(p.columns)
    assert set(p["weak_label"].unique()) <= {0,1}

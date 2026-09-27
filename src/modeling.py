from pathlib import Path
import numpy as np
import pandas as pd
import joblib
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from sklearn.model_selection import GroupShuffleSplit
from .features import model_columns

def _split(pairs, seed=42):
    # Group by neuron sample to reduce pair leakage across train/test.
    groups = pairs["neuron_sample"].astype(str)
    if groups.nunique() >= 2:
        gss = GroupShuffleSplit(n_splits=1, test_size=.25, random_state=seed)
        tr, te = next(gss.split(pairs, pairs["weak_label"], groups=groups))
    else:
        rng = np.random.default_rng(seed)
        idx = rng.permutation(len(pairs)); cut = int(.75*len(idx))
        tr, te = idx[:cut], idx[cut:]
    return tr, te

def train_models(pairs, outdir="results", seed=42):
    cols = model_columns(pairs)
    X = pairs[cols]
    y = pairs["weak_label"].astype(int)
    tr, te = _split(pairs, seed)
    models = {
        "logistic_regression": Pipeline([
            ("impute", SimpleImputer(strategy="median")),
            ("scale", StandardScaler()),
            ("clf", LogisticRegression(max_iter=1500, class_weight="balanced", random_state=seed))
        ]),
        "random_forest": Pipeline([
            ("impute", SimpleImputer(strategy="median")),
            ("clf", RandomForestClassifier(
                n_estimators=100, min_samples_leaf=4, class_weight="balanced",
                n_jobs=-1, random_state=seed))
        ])
    }
    metrics, fitted = [], {}
    for name, model in models.items():
        model.fit(X.iloc[tr], y.iloc[tr])
        prob = model.predict_proba(X.iloc[te])[:,1]
        metrics.append({
            "model":name,
            "AUROC":roc_auc_score(y.iloc[te], prob),
            "AUPRC":average_precision_score(y.iloc[te], prob),
            "Brier":brier_score_loss(y.iloc[te], prob),
            "n_train":len(tr), "n_test":len(te)
        })
        fitted[name] = model
    met = pd.DataFrame(metrics).sort_values(["AUPRC","AUROC"], ascending=False)
    best_name = met.iloc[0]["model"]
    best = fitted[best_name]
    # Refit after held-out model selection for final scoring artifact.
    best.fit(X, y)
    out = Path(outdir); (out/"models").mkdir(parents=True, exist_ok=True)
    joblib.dump({"model":best,"columns":cols,"name":best_name}, out/"models"/"best_model.joblib")
    scored = pairs.copy()
    scored["coupling_score"] = best.predict_proba(X)[:,1]
    return met, scored, best, cols

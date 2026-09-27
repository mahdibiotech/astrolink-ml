import scanpy as sc
import pandas as pd

def load_and_prepare_h5ad(path, cell_type_col, condition_col, sample_col,
                          min_genes=200, min_cells=3, max_pct_mito=20,
                          target_sum=10000, n_hvg=2000):
    adata = sc.read_h5ad(path)
    for col in [cell_type_col, condition_col]:
        if col not in adata.obs:
            raise ValueError(f"Missing required .obs column: {col}")
    if sample_col not in adata.obs:
        adata.obs[sample_col] = adata.obs[condition_col].astype(str)

    adata.var_names_make_unique()
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
    adata = adata[adata.obs["n_genes_by_counts"] >= min_genes].copy()
    adata = adata[adata.obs["pct_counts_mt"] <= max_pct_mito].copy()
    sc.pp.filter_genes(adata, min_cells=min_cells)
    sc.pp.normalize_total(adata, target_sum=target_sum)
    sc.pp.log1p(adata)

    # Dense conversion is deliberately limited to selected pathway genes downstream.
    meta = adata.obs[[cell_type_col, condition_col, sample_col]].copy()
    meta.columns = ["cell_type","condition","sample_id"]
    return adata, meta

def pathway_expression_frame(adata, required_genes):
    present = [g for g in required_genes if g in adata.var_names]
    if not present:
        raise ValueError("None of the requested pathway genes are present in the AnnData.")
    sub = adata[:, present]
    X = sub.X.toarray() if hasattr(sub.X, "toarray") else sub.X
    return pd.DataFrame(X, index=adata.obs_names, columns=present)

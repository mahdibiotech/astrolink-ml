import numpy as np
import pandas as pd
from .pathways import PATHWAYS, ASTRO_EXPORT, NEURON_USE

def make_demo(seed=42, n_cells=900):
    rng = np.random.default_rng(seed)
    genes = sorted(set(sum(PATHWAYS.values(), []) + ASTRO_EXPORT + NEURON_USE +
                       ["Aldoc","Aqp4","Gfap","Slc1a2","Rbfox3","Snap25","Syp","Tubb3"]))
    cell_types = rng.choice(["Neuron","Astrocyte","Other"], n_cells, p=[0.48,0.34,0.18])
    conditions = rng.choice(["control","perturbed"], n_cells)
    samples = np.array([f"{c}_{rng.integers(1,5)}" for c in conditions])

    X = rng.gamma(shape=1.6, scale=0.8, size=(n_cells, len(genes)))
    gi = {g:i for i,g in enumerate(genes)}

    def bump(mask, gene_list, amount):
        for g in gene_list:
            if g in gi:
                X[mask, gi[g]] += rng.gamma(2.0, amount, mask.sum())

    neu = cell_types == "Neuron"
    ast = cell_types == "Astrocyte"
    pert = conditions == "perturbed"

    bump(neu, ["Rbfox3","Snap25","Syp","Tubb3","Slc2a3","Slc16a7","Ldhb"], 1.4)
    bump(ast, ["Aldoc","Aqp4","Gfap","Slc1a2","Slc1a3","Glul","Slc16a1"], 1.5)
    # Simulated perturbation: attenuated astrocytic lactate/glutamate program.
    bump(ast & ~pert, ["Ldha","Slc16a1","Slc1a2","Slc1a3","Glul"], 1.1)
    bump(ast & pert, ["Ldha","Slc16a1","Slc1a2","Slc1a3","Glul"], 0.35)

    expr = pd.DataFrame(np.log1p(X), columns=genes,
                        index=[f"cell_{i:05d}" for i in range(n_cells)])
    meta = pd.DataFrame({"cell_type":cell_types, "condition":conditions,
                         "sample_id":samples}, index=expr.index)
    return expr, meta

# Methodology

## Scientific objective
Prioritize neuron–astrocyte pairs whose transcriptional states are compatible with
metabolic coupling, then compare the predicted coupling landscape across conditions.

## Representation
Each cell is summarized by pathway-level expression scores. A candidate pair receives:
- neuron and astrocyte pathway scores,
- absolute differences,
- score products,
- three explicit complementarity features.

## Validation hierarchy
**Level 0 — software validation:** synthetic data + weak labels (implemented here).

**Level 1 — public-data biological plausibility:** reproduce known cell identities,
pathway patterns, developmental/perturbation shifts.

**Level 2 — orthogonal computational validation:** compare with NeuronChat and/or scFEA.

**Level 3 — spatial/experimental validation:** spatial adjacency, paired measurements,
perturbation response, or host-team ground truth.

Only Level 3 can strongly support a cell-pair interaction claim.

## Leakage control
Cell-pair datasets are combinatorial. Ordinary random pair splitting leaks cell identity.
Validation should be grouped at the biological replicate/animal level whenever possible.

## Statistics
For a publication-grade control-vs-perturbation claim, do not test millions of cell pairs
as independent observations. Aggregate at the animal/sample level or use a hierarchical
model that respects biological replication.

# 90-second interview pitch

I built AstroLink-ML because I wanted to understand the computational problem behind the
internship before applying. My previous work focused on reproducible transcriptomic
pipelines and benchmarking. Here I transferred that approach to single-cell data.

The prototype does not claim that dissociated scRNA-seq reveals physical cell pairs.
Instead, it builds interpretable metabolic features for neurons and astrocytes, generates
candidate pairs, benchmarks simple machine-learning models, and measures how coupling
scores change between conditions.

The key design choice is validation. Cell pairs are combinatorial, so a naive random split
can leak the same biological cells into train and test sets. I therefore designed the
workflow around group-aware validation and I explicitly separate weak computational labels
from experimental ground truth.

The next step I would most like to discuss with your team is how your existing method
defines or validates positive neuron–astrocyte pairs, and whether spatial information,
metabolic flux estimates, or perturbation-specific labels can provide orthogonal evidence.

[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

# AstroLink-ML

**Pathway-aware inference of astrocytic and neuronal metabolic states from single-cell transcriptomics**

[![Python](https://img.shields.io/badge/Python-3.x-3776AB?logo=python&logoColor=white)](https://www.python.org/) [![Scanpy](https://img.shields.io/badge/Scanpy-single--cell-2C728E)](https://scanpy.readthedocs.io/) [![scikit--learn](https://img.shields.io/badge/scikit--learn-ML-F7931E?logo=scikitlearn&logoColor=white)](https://scikit-learn.org/) [![GEO](https://img.shields.io/badge/Data-GEO-4B8BBE)](https://www.ncbi.nlm.nih.gov/geo/)

**Project focus:** pathway-level feature engineering, cross-developmental ML robustness, matched null models and exploratory perturbation validation.

AstroLink-ML is a reproducible computational framework designed to explore metabolic state structure in astrocytes and neuronal-lineage cells from single-cell RNA-seq data.

The project was developed as a technical demonstration inspired by questions around astrocyte-neuron metabolic communication.

Rather than interpreting dissociated scRNA-seq as direct evidence of physical cell-cell interaction or metabolic flux, AstroLink-ML focuses on:

- pathway-level metabolic representations;
- cross-developmental machine-learning robustness;
- matched random null models;
- mechanistic gene-level analyses;
- state-level glutamate-glutamine complementarity;
- validation in an independent astrocyte-perturbation dataset.

---

## Scientific question

Can pathway-aware representations of single-cell transcriptomes:

1. distinguish astrocytic and neuronal-lineage metabolic states;
2. generalize across developmental stages;
3. outperform matched random representations;
4. characterize glutamate-glutamine state complementarity;
5. detect reproducible metabolic-state changes after experimental astrocyte activation?

---

# Overview

![AstroLink-ML scientific summary](results/final/astrolink_ml_scientific_summary.png)

### Selected analysis outputs

**Metabolic pathway patterns**

![Pathway heatmap](results/figures/GSE186003/v3_ucell_pathway_heatmap.png)

**Glutamate–glutamine state complementarity**

![Glutamate–glutamine complementarity](results/figures/GSE186003/glutamate_glutamine_complementarity.png)

**Model evaluation**

![Model metrics](results/figures/model_metrics.png)

The project contains two complementary analyses.

### GSE186003

Mouse postnatal dorsal V-SVZ single-cell RNA-seq.

Developmental stages:

- P2
- P12
- P22

Selected populations:

- astrocytes;
- GABAergic lineage;
- GLUergic lineage.

This dataset is used for:

- pathway representation benchmarking;
- cross-age machine learning;
- feature ablation;
- matched random null models;
- mechanistic gene analysis;
- glutamate-glutamine complementarity.

### GSE154208

Independent mouse cortex/hippocampus single-cell RNA-seq dataset with chemogenetic astrocyte activation.

Experimental design:

- CNO-treated: samples 104 and 105;
- Saccharin control: samples 106 and 107.

This dataset is used as an exploratory independent perturbation validation of astrocytic metabolic states.

---

## Workflow architecture

```mermaid
flowchart TD
  A[Public scRNA-seq datasets<br/>GSE186003 · GSE154208] --> B[QC and cell selection]
  B --> C[Metabolic pathway scores<br/>MSigDB / UCell]
  C --> D[Pathway and gene-level features]
  D --> E[Machine learning<br/>Logistic Regression · Random Forest]
  E --> F[Cross-age validation]
  E --> G[Feature ablation and matched nulls]
  F --> H[Glutamate–glutamine state analysis]
  G --> H
  H --> I[Independent perturbation dataset]
```

# Workflow

```text
                  ┌──────────────────────┐
                  │   Public scRNA-seq   │
                  └──────────┬───────────┘
                             │
                             ▼
                  ┌──────────────────────┐
                  │ QC / cell selection  │
                  └──────────┬───────────┘
                             │
                             ▼
             ┌───────────────────────────────┐
             │ Metabolic pathway signatures │
             │        MSigDB / UCell         │
             └──────────────┬────────────────┘
                            │
              ┌─────────────┴─────────────┐
              │                           │
              ▼                           ▼
     ┌─────────────────┐        ┌──────────────────┐
     │ Pathway features│        │ Mechanistic genes│
     └────────┬────────┘        └────────┬─────────┘
              │                          │
              └────────────┬─────────────┘
                           ▼
              ┌─────────────────────────┐
              │ Machine-learning models │
              │ Logistic Regression     │
              │ Random Forest           │
              └────────────┬────────────┘
                           │
           ┌───────────────┼────────────────┐
           ▼               ▼                ▼
     Cross-age        Ablation tests     Null models
     validation
           │
           ▼
 Glutamate-glutamine
 state complementarity
           │
           ▼
 Independent perturbation
 validation

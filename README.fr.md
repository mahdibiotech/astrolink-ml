[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

# AstroLink-ML

**Inférence des états métaboliques astrocytaires et neuronaux à partir de transcriptomes single-cell, guidée par les voies biologiques.**

[![Python](https://img.shields.io/badge/Python-3.x-3776AB?logo=python&logoColor=white)](https://www.python.org/) [![Scanpy](https://img.shields.io/badge/Scanpy-single--cell-2C728E)](https://scanpy.readthedocs.io/) [![scikit--learn](https://img.shields.io/badge/scikit--learn-ML-F7931E?logo=scikitlearn&logoColor=white)](https://scikit-learn.org/) [![GEO](https://img.shields.io/badge/Données-GEO-4B8BBE)](https://www.ncbi.nlm.nih.gov/geo/)

**Positionnement :** ingénierie de variables fondées sur les voies, robustesse de modèles entre stades développementaux, modèles nuls appariés et validation exploratoire par perturbation.

AstroLink-ML est un cadre de calcul reproductible destiné à explorer l’organisation des états métaboliques des astrocytes et des cellules de la lignée neuronale à partir de données de RNA-seq single-cell.

Ce projet est un démonstrateur technique inspiré par les questions relatives à la communication métabolique entre astrocytes et neurones. Les données scRNA-seq dissociées ne sont pas interprétées comme une preuve directe d’interactions physiques entre cellules ni de flux métabolique.

## Question scientifique

Le projet étudie si des représentations transcriptomiques fondées sur les voies métaboliques peuvent :
- distinguer les états métaboliques astrocytaires et neuronaux ;
- se généraliser entre stades développementaux ;
- faire mieux que des représentations aléatoires comparables ;
- caractériser la complémentarité des états glutamate–glutamine ;
- détecter des changements reproductibles après activation expérimentale des astrocytes.

### Exemples de résultats visuels

**Résumé scientifique**

![Résumé scientifique AstroLink-ML](results/final/astrolink_ml_scientific_summary.png)

**Profils des voies métaboliques**

![Heatmap des voies métaboliques](results/figures/GSE186003/v3_ucell_pathway_heatmap.png)

**Complémentarité glutamate–glutamine**

![Complémentarité glutamate–glutamine](results/figures/GSE186003/glutamate_glutamine_complementarity.png)

**Évaluation des modèles**

![Métriques des modèles](results/figures/model_metrics.png)

## Jeux de données

### GSE186003
Données scRNA-seq de la zone V-SVZ dorsale postnatale de souris, aux stades P2, P12 et P22. Les populations étudiées comprennent les astrocytes ainsi que les lignées GABAergique et glutamatergique. Ce jeu sert aux comparaisons de représentations, à l’apprentissage automatique inter-âges, aux tests d’ablation, aux modèles nuls et aux analyses mécanistiques.

### GSE154208
Jeu indépendant de scRNA-seq du cortex et de l’hippocampe de souris, avec activation astrocytaire chimiogénétique. Les échantillons 104 et 105 sont traités au CNO ; les échantillons 106 et 107 sont des témoins saccharine. Il est utilisé comme validation exploratoire indépendante de perturbation.

## Schéma du workflow

```mermaid
flowchart TD
  A[Jeux scRNA-seq publics<br/>GSE186003 · GSE154208] --> B[QC et sélection cellulaire]
  B --> C[Scores de voies métaboliques<br/>MSigDB / UCell]
  C --> D[Variables voies et gènes]
  D --> E[Apprentissage automatique<br/>Régression logistique · Random Forest]
  E --> F[Validation inter-âges]
  E --> G[Ablation et modèles nuls appariés]
  F --> H[Analyse glutamate–glutamine]
  G --> H
  H --> I[Jeu indépendant de perturbation]
```

## Workflow

1. Chargement des données scRNA-seq publiques.
2. Contrôle qualité et sélection des cellules.
3. Calcul de signatures de voies métaboliques (MSigDB / UCell).
4. Construction de variables de voies et de variables mécanistiques au niveau des gènes.
5. Entraînement de modèles de régression logistique et de forêts aléatoires.
6. Validation inter-âges, ablation de variables et comparaison à des modèles nuls appariés.
7. Analyse de la complémentarité glutamate–glutamine et validation indépendante par perturbation.

## Technologies

- Python, Scanpy et AnnData pour l’analyse single-cell ;
- signatures de voies métaboliques et scores UCell ;
- scikit-learn pour l’apprentissage automatique ;
- pandas, NumPy et outils de visualisation ;
- données publiques GEO.

## Portée et limites

AstroLink-ML est un démonstrateur exploratoire. Les scores de voies et les prédictions de modèles décrivent des états transcriptionnels ; ils ne mesurent pas directement les flux métaboliques ni les échanges moléculaires entre cellules. Les résultats doivent être interprétés en tenant compte des limites des données dissociées, des annotations cellulaires et de la validation sur des jeux indépendants.

## Auteur

**Mahdi Attabi** · [GitHub](https://github.com/mahdibiotech)

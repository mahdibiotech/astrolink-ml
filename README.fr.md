[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

# AstroLink-ML

**Inférence des états métaboliques astrocytaires et neuronaux à partir de transcriptomes single-cell, guidée par les voies biologiques.**

AstroLink-ML est un cadre de calcul reproductible destiné à explorer l’organisation des états métaboliques des astrocytes et des cellules de la lignée neuronale à partir de données de RNA-seq single-cell.

Ce projet est un démonstrateur technique inspiré par les questions relatives à la communication métabolique entre astrocytes et neurones. Les données scRNA-seq dissociées ne sont pas interprétées comme une preuve directe d’interactions physiques entre cellules ni de flux métabolique.

## Question scientifique

Le projet étudie si des représentations transcriptomiques fondées sur les voies métaboliques peuvent :
- distinguer les états métaboliques astrocytaires et neuronaux ;
- se généraliser entre stades développementaux ;
- faire mieux que des représentations aléatoires comparables ;
- caractériser la complémentarité des états glutamate–glutamine ;
- détecter des changements reproductibles après activation expérimentale des astrocytes.

## Jeux de données

### GSE186003
Données scRNA-seq de la zone V-SVZ dorsale postnatale de souris, aux stades P2, P12 et P22. Les populations étudiées comprennent les astrocytes ainsi que les lignées GABAergique et glutamatergique. Ce jeu sert aux comparaisons de représentations, à l’apprentissage automatique inter-âges, aux tests d’ablation, aux modèles nuls et aux analyses mécanistiques.

### GSE154208
Jeu indépendant de scRNA-seq du cortex et de l’hippocampe de souris, avec activation astrocytaire chimiogénétique. Les échantillons 104 et 105 sont traités au CNO ; les échantillons 106 et 107 sont des témoins saccharine. Il est utilisé comme validation exploratoire indépendante de perturbation.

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

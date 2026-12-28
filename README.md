# Biais de sélection observationnel dans le recensement des exoplanètes

**Projet :** Analyse Exploratoire de Données (EDA) & Data Storytelling  
**Auteur :** Mohamed Sadok Zitouni — Élève-ingénieur en 1re année  
**Établissement :** ESSAI (École Supérieure de la Statistique et de l'Analyse de l'Information), Université de Carthage  

---

## Problématique

Les catalogues d'exoplanètes recensent les planètes que nous avons **détectées**, et non nécessairement celles qui **existent**. Ce projet évalue dans quelle mesure le profil des **5 200 exoplanètes confirmées** de l'*Open Exoplanet Catalogue* est dicté par la méthode de détection utilisée, autour de trois sous-questions :

1. Les méthodes de détection identifient-elles des populations physiques différentes (rayon, période orbitale) ?
2. Mesurent-elles les mêmes grandeurs physiques (biais de complétude) ?
3. Une tendance globale agrégée masque-t-elle un effet propre à une méthode (effet de composition / paradoxe de Simpson) ?

---

## Principaux résultats

| Indicateur / Test | Résultat clé |
| :--- | :--- |
| **Effectif retenu** | **5 200** exoplanètes confirmées (sur 5 397 objets extraits) |
| **Dominance du transit** | **75,6 %** des découvertes (3 929 planètes), suivi de la vitesse radiale (**18,7 %**, 971) |
| **Biais de mesure** | Seules **29 %** (1 511 / 5 200) disposent à la fois d'un rayon et d'une masse (transit : 99 % rayon / 34 % masse ; RV : profil inverse, 12 % avec rayon) |
| **Rayon selon la méthode** | Kruskal–Wallis $H = 196$, $\varepsilon^2 = 0,048$, $n = 4\,088$, $p < 0,001$ (médianes : transit $2,4\,R_\oplus$, microlentille $9,6\,R_\oplus$, RV $12,4\,R_\oplus$, imagerie $14,5\,R_\oplus$) |
| **Période selon la méthode** | Kruskal–Wallis $H = 1\,163$, $\varepsilon^2 = 0,236$, $n = 4\,929$, $p < 0,001$ (médianes : transit $8,4$ j, timing $148$ j, RV $312$ j, imagerie $\approx 20\,800$ j) |
| **Tendance temporelle du rayon** | Données agrégées : **–0,2 %/an** ($p = 0,68$, stable) — au sein du transit : **–1,8 %/an** (IC à 95 % : 1,0 à 2,6 %/an, soit $\approx -30\,\%$ sur 20 ans) |

**Conclusion :** Les planètes que nous connaissons ne constituent pas un échantillon représentatif de celles qui existent. Avant de conclure sur les exoplanètes, il faut d'abord tenir compte de ce que chaque instrument pouvait observer.

---

## Données & méthodologie

* **Source :** *Open Exoplanet Catalogue* [1], extrait intégralement sous R via `rvest` (instantané d'octobre 2023 ; année 2023 partielle).
* **Nettoyage (5 397 → 5 200 planètes) :** exclusion de 112 objets rétractés, controversés ou candidats, de 80 objets au-delà de $13\,M_J$ et de 5 objets non confirmés ; bornes (`<`, `>`) traitées comme valeurs manquantes (`NA`).
* **Tests non paramétriques :** test de Kruskal–Wallis [2], comparaisons par paires de Wilcoxon avec correction de Holm [3] et taille d'effet $\varepsilon^2 = \frac{H - k + 1}{n - k}$ [4].
* **Régression log-linéaire :** évolution du rayon selon l'année de découverte, en données agrégées puis séparément par méthode $m$ :
  $$\log_{10}(R_i) = \beta_{0,m} + \beta_{1,m}\,\text{Année}_i + \varepsilon_i$$
* **Limites :** échantillon observationnel non aléatoire, instantané arrêté en octobre 2023, faibles effectifs en imagerie directe ($n = 58$), microlentille ($n = 205$) et *timing* ($n = 31$), non-indépendance des planètes d'un même système et seuils conventionnels de taille d'effet.

---

## Contenu du dépôt

```text
Exoplanets-Data-Analysis/
├── README.md                             # Présentation du projet et guide de reproduction
├── Poster.pdf                            # Poster scientifique A0 final (compilé en LaTeX)
├── scrap.R                               # Scraping complet de l'Open Exoplanet Catalogue (rvest)
├── data.csv                              # Jeu de données extrait (instantané d'octobre 2023)
├── analysis.R                            # Nettoyage, indicateurs, tests statistiques et régressions
├── figures.R                             # Génération des 5 visualisations ggplot2 (300 DPI)
└── figures/
    ├── fig1_history_final.png            # Vagues de découvertes par année et méthode
    ├── fig2_parameter_space_final.png    # Espace période–rayon (échelle log–log)
    ├── fig3_radius_by_method_final.png   # Distribution des rayons par méthode
    ├── fig4_missingness_final.png        # Complétude rayon vs masse selon la méthode
    └── fig5_regression_final.png         # Tendance agrégée vs tendances intra-méthode

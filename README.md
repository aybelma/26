# GNN périodique 3D pour le magnétisme des pérovskites, Heusler et spinelles

Notebook Google Colab : [`GNN_magnetisme_perovskite_heusler_spinelle.ipynb`](GNN_magnetisme_perovskite_heusler_spinelle.ipynb)

[![Ouvrir dans Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/aybelma/26/blob/claude/perovskite-gnn-properties-pzn1kt/GNN_magnetisme_perovskite_heusler_spinelle.ipynb)

## Démarrage

1. Dans Colab : *Exécution → Modifier le type d'exécution → GPU*.
2. Icône 🔑 (*Secrets*) : ajouter `MP_API_KEY` (clé sur <https://next-gen.materialsproject.org/api>).
3. Mettre `RUN_LEVEL = "test"` et tout exécuter une première fois, puis `"standard"`, puis `"article"`.

Après une coupure : *Exécution → Tout exécuter*. Les étapes finies sont relues sur Google Drive et l'entraînement reprend à la dernière époque sauvegardée.

## Sorties (Google Drive, dossier `GNN_perovskite_heusler_spinelle/`)

| Dossier | Contenu |
|---|---|
| `01_brut_*` | données Materials Project, version de la base |
| `02_donnees_*` | table nettoyée, graphes, séparations |
| `02_donnees_*/03_modeles` | un dossier par entraînement : poids, historique, prédictions |
| `02_donnees_*/04_resultats_*` | tableaux CSV et `figures/` en PDF, SVG et PNG |

Ne mettez jamais votre clé API dans le notebook : ce dépôt est public.

## Monte Carlo magnétique (Fortran)

Dossier [`monte_carlo_fortran/`](monte_carlo_fortran/) : deux programmes, spinelle ABB'X4 et pérovskite AA'BB'X3, avec les modèles d'Ising, de Potts, XY et de Heisenberg.

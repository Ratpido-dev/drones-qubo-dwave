# Optimisation de flottes de drones : modèles classiques et formulations QUBO

Code du projet M1 n°18 (ISEN, décembre 2026) - Clément Lhermitte et Japhet Azaïs Selesson,
encadrant Samuel Deleplanque.

Chaque problème est résolu de deux façons : par une méthode classique (programme linéaire en
nombres entiers résolu par CBC, heuristique LPT, méthode hongroise) et par une formulation QUBO
résolue par recuit simulé (`dwave-samplers`). Les QUBO sont construits avec `dimod` et peuvent
être envoyés tels quels à un recuit quantique D-Wave.

## Installation

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Testé avec Python 3.14.

## Contenu

| Script | Rôle | Section du rapport | Résultats |
|---|---|---|---|
| `makespan_qubo.py` | Livraison depuis un camion, première version (vitesse unique) | Rapport à mi-parcours | `results_makespan.json` |
| `livraison.py` | Livraison depuis un camion : vitesses par phase, batterie, précédence, deux formulations QUBO | 4.2 à 4.7 | `results_livraison.json` |
| `dichotomie.py` | Recherche de l'horizon : descente contre dichotomie | 4.7 | `results_dichotomie.json` |
| `spectacle3d.py` | Spectacle de drones en 3D : changement de figure sans collision | 5.1 | `results_spectacle3d.json` |
| `drone_qubo.py` | Affectation de tâches sous contrainte de batterie | 5.2 | `results.json` |
| `recalibrage.py` | Réglage de la pénalisation déséquilibrée pour l'affectation | 5.2 | `results_recalibrage.json` |
| `tables.py` | Génère les tableaux LaTeX du rapport depuis les fichiers `results_*.json` | - | `tables/*.tex` |

Les fichiers `results_*.json` fournis sont ceux qui ont servi au rapport.

## Reproduire les résultats

```bash
python livraison.py
python dichotomie.py
python spectacle3d.py fig_spectacle3d.pdf
python drone_qubo.py
python recalibrage.py
python tables.py
```

Les essais tournent sur 8 processus. Sur un ordinateur portable, `livraison.py` et
`spectacle3d.py` demandent plusieurs dizaines de minutes chacun.

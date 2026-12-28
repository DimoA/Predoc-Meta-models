# M114 — TP « Quand le calcul coûte cher » : plan d'expériences et métamodèles

Travaux pratiques du module M114 (Modélisation mathématique, première année du cycle ingénieur).
Les étudiants travaillent sur un simulateur numérique de **trempe d'un rond en acier** (équation de la chaleur radiale, volumes finis, schéma explicite, caléfaction) qui donne la dureté à cœur en fonction de quatre entrées. Ils :

1. mesurent le coût d'un calcul et choisissent un **plan d'expériences** de 40 points (hasard, hypercube latin, hypercube latin maximin) ;
2. ajustent deux **métamodèles** (polynôme de degré 2 et krigeage), mesurent leur erreur (validation croisée et 300 points de test), puis **utilisent** le krigeage pour propager la dispersion d'une production par Monte-Carlo et estimer son taux de rebut.

## Ouvrir le TP dans Google Colab

[![Ouvrir dans Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/DimoA/Predoc-Meta-models/blob/main/notebooks/TP_Metamodeles_Etudiants.ipynb)

Dans Colab : *Fichier > Enregistrer une copie dans Drive*, puis exécutez les cellules dans l'ordre, en commençant par la cellule **Mise en place**. Elle écrit elle-même le simulateur et les points de test : aucun fichier n'est à télécharger.

## Contenu

| Dossier | Fichier | Rôle |
|---|---|---|
| `enonce/` | `TP_Metamodeles_Enonce.pdf` | énoncé (3 pages) |
| | `TP_Metamodeles_Enonce.tex` | source LaTeX (XeLaTeX, police TeX Gyre Heros) |
| `notebooks/` | `TP_Metamodeles_Etudiants.ipynb` | notebook à compléter (6 lignes, chacune avec un commentaire `# Indication :`) |
| `simulateur/` | `simulateur_trempe.py` | le simulateur (déjà intégré au notebook ; fourni pour un usage local) |
| | `points_test_trempe.csv` | 300 calculs du simulateur faits à l'avance, réservés à la validation |

## Travailler en local (facultatif)

```bash
pip install -r requirements.txt
jupyter notebook notebooks/TP_Metamodeles_Etudiants.ipynb
```

## Rendu

`TP_Metamodeles_Nom_Prenom.ipynb`, exécuté de bout en bout, avec figures, interprétations et synthèse, déposé sur Canvas.

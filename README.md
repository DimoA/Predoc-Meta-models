# M114 — Lab "When computing is expensive": design of experiments and metamodels

Lab session of the M114 module (Mathematical modelling, first year of the engineering cycle).
Students work on a numerical simulator of the **quenching of a steel bar** (radial heat equation, finite volumes, explicit scheme, film boiling) that returns the core hardness as a function of four inputs. They:

1. measure the cost of a run and choose a **design of experiments** of 40 points (random, Latin hypercube, maximin Latin hypercube);
2. fit two **metamodels** (quadratic polynomial and kriging), measure their error (cross-validation and 300 test points), then **use** the kriging model to propagate the scatter of a production line by Monte Carlo and estimate its scrap rate.

## Open the lab in Google Colab

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/DimoA/Predoc-Meta-models/blob/main/notebooks/Lab_Metamodels_Students.ipynb)

In Colab: *File > Save a copy in Drive*, then run the cells in order, starting with the **Setup** cell. It writes the simulator and the test points itself: no file needs to be downloaded.

## Contents

| Folder | File | Role |
|---|---|---|
| `handout/` | `Lab_Metamodels_Handout.pdf` | lab handout (3 pages) |
| | `Lab_Metamodels_Handout.tex` | LaTeX source (XeLaTeX, TeX Gyre Heros font) |
| `notebooks/` | `Lab_Metamodels_Students.ipynb` | notebook to complete (6 lines, each with a `# Hint:` comment) |
| `simulator/` | `quench_simulator.py` | the simulator (already embedded in the notebook; provided for local use) |
| | `quench_test_points.csv` | 300 simulator runs done in advance, kept for validation |

## Working locally (optional)

```bash
pip install -r requirements.txt
jupyter notebook notebooks/Lab_Metamodels_Students.ipynb
```

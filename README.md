# Phenotype similarity prediction with functional gene embeddings

Team project for **P10** of the TUM course *Machine Learning for Human Genetics* (WS 2026/27), mentored by Anna von Bachmann and Eva Holtkamp (Gagneur lab).

Rare-disease diagnostics ranks candidate genes by how similar a patient's phenotypes (HPO terms) are to the phenotypes known for each gene. Genes without phenotype annotations can't be scored that way. We predict patient–gene phenotype similarity from **functional gene embeddings** (expression, protein structure, …), which exist for every gene, and benchmark embeddings, model architectures and similarity metrics on how well they recover the causal gene.

Full description: [docs/task.md](docs/task.md) · Papers: [docs/references](docs/references/README.md) · Board: [Phenotype similarity project](https://github.com/users/samzirbo/projects/4)

## Goals

1. Integrate different biological modalities into gene embeddings to predict patient–gene phenotype similarity.
2. Benchmark embeddings and model architectures on predicting phenotype similarity and ranking causal genes.
3. Compare different phenotype similarity metrics.

## Repository layout

```
.
├── data/                 # local data, not committed (see data/README.md)
├── docs/
│   ├── task.md           # project description from the course
│   └── references/       # papers (PDFs) + index
├── notebooks/            # exploration and figures
├── results/              # metrics, plots, model outputs (large files not committed)
├── scripts/              # runnable entry points (data prep, training, evaluation)
├── src/phenosim/         # reusable package code
└── .github/              # issue/PR templates, workflows
```

## Getting started

```bash
git clone https://github.com/samzirbo/phenotype-similarity.git
cd phenotype-similarity
# environment setup: to be decided in the infrastructure issue
```

## How we work

- **Every piece of work is an issue** on the project board. Columns: Backlog → Ready → In progress → In review → Done. Set *Priority*, *Size*, *Area* and a milestone when you create one.
- **Branch per issue**, named `<issue-number>-short-name` (e.g. `12-linear-baseline`), and open a pull request that says `Closes #12`. Merging moves the card to Done.
- Questions for the mentors get the `mentor-question` label, so we can collect them before each meeting.
- Don't commit raw data, model weights or anything over a few MB; put them under `data/` or `results/` (git-ignored) and write down where they came from.

## Milestones

| Milestone | Covers | Target |
|---|---|---|
| M1 Setup & data | repo, environment, data loading for phenopackets, embeddings and similarity scores | 18 Dec 2026 |
| M2 Baseline & evaluation | linear baseline, prediction-quality and causal-gene-ranking metrics | 8 Jan 2027 |
| M3 Benchmark | embeddings & combinations, architectures, similarity metrics, comparison to Exomiser/LIRICAL | 25 Jan 2027 |
| M4 Analysis & presentation | interpretation, figures, slides | 1 Feb 2027 (talks 2 & 4 Feb) |
| M5 Report | written report | after the presentations |

## Team

| Name | GitHub |
|---|---|
| Sam | [@samzirbo](https://github.com/samzirbo) |
|  |  |
|  |  |

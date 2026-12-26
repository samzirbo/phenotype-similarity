# Phenotype similarity prediction with functional gene embeddings

Team project for the TUM course *Machine Learning for Human Genetics* (WS 2026/27), mentored by Anna von Bachmann and Eva Holtkamp (Gagneur lab).

Rare-disease diagnostics ranks candidate genes by how similar a patient's phenotypes (HPO terms) are to the phenotypes known for each gene. Genes without phenotype annotations can't be scored that way. We predict patient–gene phenotype similarity from **functional gene embeddings** (expression, protein structure, …), which exist for every gene, and benchmark embeddings, model architectures and similarity metrics on how well they recover the causal gene.

Full description: [docs/task.md](docs/task.md) · Papers: [docs/references](docs/references/README.md) · Board: [Phenotype similarity project](https://github.com/users/samzirbo/projects/4)

## Goals

1. Integrate different biological modalities into gene embeddings to predict patient–gene phenotype similarity.
2. Benchmark embeddings and model architectures on predicting phenotype similarity and ranking causal genes.
3. Compare different phenotype similarity metrics.

## Repository layout

```
.
├── data/                 # datasets (see data/README.md)
├── docs/
│   ├── task.md           # project description from the course
│   ├── colab.md          # how to run on Google Colab
│   └── references/       # papers (PDFs) + index
├── notebooks/            # exploration and figures; 00-colab-setup.ipynb for Colab
├── results/              # metrics, plots, model outputs
├── scripts/              # runnable entry points (data prep, training, evaluation)
├── src/                  # shared code, importable as `src`
├── pyproject.toml        # dependencies (managed with uv)
├── uv.lock               # exact versions, commit it whenever it changes
└── .python-version       # Python 3.12
```

## Getting started

Locally, with [uv](https://docs.astral.sh/uv/getting-started/installation/) (`brew install uv` on a Mac):

```bash
git clone https://github.com/samzirbo/phenotype-similarity.git
cd phenotype-similarity
uv sync                    # installs Python 3.12 if needed, creates .venv, installs everything from uv.lock
uv run pre-commit install  # once per clone: runs ruff on every commit
uv run python scripts/prepare_data.py  # data/raw/ downloads and data/processed/ scores (--help)
uv run python scripts/run_experiment.py omics  # 5-fold CV of the ridge baseline -> results/ridge-omics/
uv run jupyter lab         # or pick the .venv kernel in VS Code
uv run python scripts/...  # run a script inside the environment
```

Adding a package: `uv add <package>` (or `uv add --dev <package>` for tools like Jupyter), then commit `pyproject.toml` and `uv.lock` together. After pulling someone else's change, run `uv sync` again.

**Code style**: [ruff](https://docs.astral.sh/ruff/) lints and formats `.py` files and notebooks on every commit, fixing what it can on its own (import order, unused imports, formatting). If it changes anything, the commit stops so you can look: `git add -u` and commit again. To skip the wait, install the Ruff extension in VS Code / Cursor and turn on format-on-save; it uses the same settings from `pyproject.toml`. To clean everything by hand: `uv run ruff check --fix . && uv run ruff format .`

On Google Colab (GPU): see [docs/colab.md](docs/colab.md) and open `notebooks/00-colab-setup.ipynb`.

## How we work

- **Access**: the repo is public, so anyone can clone it. Only the team (below) can push.
- **Every piece of work is an issue** on the board: Backlog → In progress → Done. When you create one, set *Priority* (High / Medium / Low), *Area* and a milestone, and assign yourself when you pick it up.
- **Branch per issue**, named `<github-username>/<issue-number>-short-name` (e.g. `samzirbo/12-linear-baseline`).
- **Pull requests say which issue they close**: put `Closes #12` in the description. Merging the PR then closes the issue and moves its card to Done.
- **Questions for the mentors** get the `mentor-question` label, so we can collect them before each meeting.

## Milestones

| Milestone | Covers | Target |
|---|---|---|
| M1 Setup & data | repo, environment, data loading for phenopackets, embeddings and similarity scores | – |
| M2 Baseline & evaluation | linear baseline, prediction-quality and causal-gene-ranking metrics | – |
| M3 Benchmark | embeddings & combinations, architectures, similarity metrics, comparison to Exomiser/LIRICAL | – |
| M4 Analysis & presentation | interpretation, figures, slides | – |
| M5 Report | written report | – |

## Team

- [@samzirbo](https://github.com/samzirbo)
- [@HolyTOP](https://github.com/HolyTOP)
- [@Sobhan1313](https://github.com/Sobhan1313)

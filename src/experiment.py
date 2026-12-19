"""One experiment: dataset -> gene split -> model -> metrics -> saved results.

    from src.experiment import cross_validate, save
    from src.models import Bilinear

    table = cross_validate(Bilinear(), "omics")   # one row per fold, model and oracle
    save(table, "bilinear-omics")                # results/bilinear-omics/

Each fold trains on the training genes outside it and scores its genes (`valid`); the test genes
are scored only once, at the end, with `test`.
"""

import json
from functools import lru_cache

import pandas as pd

from src.constants import N_FOLDS, ROOT
from src.dataset import Dataset, Part
from src.evaluation import evaluate
from src.patient_embedding import phenotype_profile

RESULTS_DIR = ROOT / "results"


@lru_cache(maxsize=N_FOLDS)
def load(embedding: str, fold: int | None = None, genes: tuple[str, ...] | None = None) -> Dataset:
    """`Dataset.load`, the folds of the last embedding cached: reading the scores takes seconds."""
    return Dataset.load(embedding, fold, genes)


def score(model, data: Dataset, held_out: Part) -> list[dict]:
    """Fit `model` on the training genes, evaluate it and the oracle on `held_out`."""
    Z = phenotype_profile(data.patients)
    pred = model.fit(data.train.X, Z, data.train.Y).predict(held_out.X, Z)
    causal = data.patients.gene
    return [
        {"model": "model"} | evaluate(pred, held_out, causal),
        {"model": "oracle"} | evaluate(held_out.Y, held_out, causal),
    ]


def cross_validate(
    model, embedding: str, folds=range(N_FOLDS), genes: tuple[str, ...] | None = None
) -> pd.DataFrame:
    """Metrics of `model` and of the oracle on each validation fold.

    `genes` keeps only those genes: pass the genes several embeddings share to compare them fairly.
    """
    rows = []
    for fold in folds:
        data = load(embedding, fold, genes)
        rows += [{"fold": fold} | row for row in score(model, data, data.valid)]
    return pd.DataFrame(rows)


def test(model, embedding: str) -> pd.DataFrame:
    """Train on all training genes and score the test genes. Run once, with the final choice."""
    data = load(embedding)
    return pd.DataFrame(score(model, data, data.test))


def summary(table: pd.DataFrame) -> pd.DataFrame:
    """Mean over the folds, model and oracle side by side."""
    return table.drop(columns="fold", errors="ignore").groupby("model").mean().T


def save(table: pd.DataFrame, name: str, **config) -> None:
    """Write `results/<name>/`: config.json, folds.csv and summary.csv."""
    out = RESULTS_DIR / name
    out.mkdir(parents=True, exist_ok=True)
    (out / "config.json").write_text(json.dumps(config, indent=2, default=str) + "\n")
    table.to_csv(out / "folds.csv", index=False)
    summary(table).to_csv(out / "summary.csv")

"""Cross-validation of one model on one embedding, with random and the oracle as references.

    from src.experiment import cross_validate, summarize
    folds, per_patient = cross_validate("omics", lambda: RidgeRegression(alpha=1e-4))
    summary = summarize(folds)

For each fold k a fresh model is fitted on the other four folds and predicts fold k. Metrics are
computed per fold on three sets of candidate genes, then averaged with a 95% interval:

- `training`: the training genes, scored by the model that saw them (does it fit at all?).
- `fold`: only the held-out fold's genes (~840 candidates per patient).
- `all-cv`: every cross-validation gene, each scored by the model that did not see it (~4,140
  candidates), for the patients of fold k. Only ranks: the scores come from five models.

Random shuffles the model's held-out predictions within each patient; the oracle uses the true
scores. Rank metrics are given per patient and per causal gene (see `src.evaluation`). Patients
are those whose causal gene is a training gene; the test genes are never loaded.
"""

from collections.abc import Callable

import numpy as np
import pandas as pd

from src.constants import N_FOLDS
from src.dataset import Dataset
from src.evaluation import causal_ranks, fit_metrics, interval, rank_metrics
from src.models import Model

BY = ("patient", "gene")


def metrics(pred: pd.DataFrame, causal: pd.Series, true: np.ndarray | None = None) -> list[dict]:
    """Rank metrics per patient and per causal gene, plus fit metrics when `true` is given."""
    fit = fit_metrics(pred.to_numpy(), true) if true is not None else {}
    ranks = causal_ranks(pred, causal)
    return [
        {"by": by, **fit, **rank_metrics(ranks, causal, by), "patients": len(ranks)} for by in BY
    ]


def run_fold(
    data: Dataset, model: Model, rng: np.random.Generator
) -> tuple[list[dict], dict[str, pd.DataFrame]]:
    """Fit `model` on the training genes of `data`; metric rows and held-out scores per source."""
    causal = data.patients.gene[data.patients.split == "train"]
    patients = data.patients.index
    model.fit(data.train.X, data.train.Y)

    fitted = pd.DataFrame(model.predict(data.train.X), data.train.genes, patients)
    rows = [
        {"genes": "training", "scores": "model", **r} for r in metrics(fitted, causal, data.train.Y)
    ]

    pred = model.predict(data.valid.X)
    sources = {"model": pred, "random": rng.permuted(pred, axis=0), "oracle": data.valid.Y}
    held_out = {}
    for name, values in sources.items():
        held_out[name] = pd.DataFrame(values.astype("float32"), data.valid.genes, patients)
        rows += [
            {"genes": "fold", "scores": name, **r}
            for r in metrics(held_out[name], causal, data.valid.Y)
        ]
    return rows, held_out


def cross_validate(
    embedding: str, make_model: Callable[[], Model], seed: int = 0
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Metric rows per fold, and each patient's all-cv rank for the model, random and oracle."""
    rng = np.random.default_rng(seed)
    rows, held_out = [], {}
    for k in range(N_FOLDS):
        data = Dataset.load(embedding, fold=k)
        fold_rows, fold_held_out = run_fold(data, make_model(), rng)
        rows += [{"fold": k, **r} for r in fold_rows]
        for name, scores in fold_held_out.items():
            held_out.setdefault(name, []).append(scores)

    patients = data.patients[data.patients.split == "train"]
    causal, fold = patients.gene, patients.fold
    ranks = pd.DataFrame(
        {name: causal_ranks(pd.concat(parts), causal) for name, parts in held_out.items()}
    )
    for name in ranks:
        for k in range(N_FOLDS):
            mine = ranks[name][fold[ranks.index] == k]
            rows += [
                {"fold": k, "genes": "all-cv", "scores": name, "by": by}
                | rank_metrics(mine, causal, by)
                | {"patients": len(mine)}
                for by in BY
            ]
    per_patient = ranks.join(patients[["gene", "fold"]])
    return pd.DataFrame(rows), per_patient


def summarize(folds: pd.DataFrame) -> pd.DataFrame:
    """One row per genes, scores, by and metric: mean and 95% interval over the folds."""
    keys = ["genes", "scores", "by", "metric"]
    long = folds.melt(id_vars=["fold", *keys[:3]], var_name="metric").dropna(subset="value")
    return (
        long.groupby(keys, sort=False)
        .value.apply(lambda v: interval(v.to_frame()).iloc[0])
        .unstack()
        .reset_index()
    )

"""Steps 3 to 5: train a model on each fold, evaluate it next to the oracle, save the results.

    Dataset.build ─▶ make_split ─▶ for each fold:  fit on train ─▶ predict valid ─▶ evaluate
                                                                                      │
                                      results/<run>/  config.json  folds.csv  summary.csv  ranks.csv

One fold, with genes and patients both held out:

                   genes                          patients
    train          train split, other folds       causal gene in train
    valid          this fold                      causal gene in this fold
    (never used)   test split                     causal gene in test

`test=True` instead trains on every train gene and evaluates once on the test split: do that
only at the end, for the settings chosen on the folds.
"""

import json
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from pathlib import Path

import pandas as pd

from src.constants import ROOT
from src.evaluation import evaluate, ranks
from src.models import BilinearBaseline
from src.pipeline.dataset import Dataset
from src.pipeline.split import make_split

RESULTS_DIR = ROOT / "results"

# Model name -> how to build it from the dataset and its parameters. Every model has
# `fit(Y: genes x patients)` and `predict(genes, patients) -> genes x patients`.
MODELS: dict[str, Callable] = {
    "bilinear": lambda data, **params: BilinearBaseline(
        data.embedding, data.patients.observed, **params
    ),
}


@dataclass
class Config:
    """Everything that defines a run; saved as `config.json` next to its results."""

    model: str = "bilinear"
    params: dict = field(default_factory=dict)
    embedding: str = "omics"
    n_folds: int = 5
    seed: int = 0
    ks: tuple[int, ...] = (1, 15)
    test: bool = False


def gene_parts(split: pd.DataFrame, fold: int | None) -> tuple[pd.Index, pd.Index, pd.Index]:
    """Train, held-out and unused genes: for a fold, or for the test split when `fold` is None."""
    train = (split.split == "train").to_numpy()
    if fold is None:
        return split.index[train], split.index[~train], pd.Index([])
    in_fold = split.fold.eq(fold).fillna(False).to_numpy(bool)
    return split.index[train & ~in_fold], split.index[in_fold], split.index[~train]


def run_fold(data: Dataset, split: pd.DataFrame, config: Config, fold: int | None):
    """Fit on the training part, predict the held-out one: metrics (model, oracle) and ranks."""
    train_genes, valid_genes, unused = gene_parts(split, fold)
    patients = data.patients
    train_patients = patients.index[~patients.gene.isin(valid_genes.union(unused))]
    valid_patients = patients.index[patients.gene.isin(valid_genes)]

    model = MODELS[config.model](data, **config.params)
    model.fit(data.scores.loc[train_genes, train_patients])
    pred = model.predict(valid_genes, valid_patients)
    true = data.scores.loc[valid_genes, valid_patients]

    name = "test" if fold is None else fold
    metrics = pd.DataFrame(
        {
            "model": evaluate(pred, true, patients.gene, config.ks),
            "oracle": evaluate(true, true, patients.gene, config.ks),
        }
    ).T.rename_axis("scores")
    metrics.insert(0, "fold", name)
    patient_ranks = pd.DataFrame(
        {"fold": name, "model": ranks(pred, patients.gene), "oracle": ranks(true, patients.gene)}
    )
    return metrics.reset_index(), patient_ranks


def run(config: Config, name: str, data: Dataset | None = None) -> pd.DataFrame:
    """Run every fold (or the test split), save the results to `results/<name>/`, return the
    summary: mean and standard deviation over folds, for the model and the oracle."""
    data = data or Dataset.build(config.embedding)
    split = make_split(data.genes, config.n_folds, seed=config.seed)
    folds = [None] if config.test else range(config.n_folds)
    outputs = [run_fold(data, split, config, fold) for fold in folds]
    metrics = pd.concat([m for m, _ in outputs], ignore_index=True)
    patient_ranks = pd.concat([r for _, r in outputs]).rename_axis("patient_id")

    numeric = metrics.drop(columns="fold").set_index("scores")
    summary = numeric if config.test else numeric.groupby("scores").agg(["mean", "std"])
    save(RESULTS_DIR / name, config, metrics, summary, patient_ranks)
    return summary


def save(directory: Path, config: Config, metrics, summary, patient_ranks) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "config.json").write_text(json.dumps(asdict(config), indent=2) + "\n")
    metrics.to_csv(directory / "folds.csv", index=False, float_format="%.4f")
    summary.to_csv(directory / "summary.csv", float_format="%.4f")
    patient_ranks.to_csv(directory / "ranks.csv", float_format="%.1f")

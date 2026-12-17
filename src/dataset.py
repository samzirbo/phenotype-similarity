"""Patients, genes, embeddings and target scores joined on gene, with the fixed split.

    from src.dataset import Dataset

    data = Dataset.load("omics")
    data.train.X, data.train.Y   # embeddings (genes x d), true scores (genes x patients)
    data.test.X, data.test.Y     # genes the model never sees during training

Every row is a gene (its symbol is in `.genes`), every column of `Y` a patient (`data.patients`).
"""

from collections.abc import Collection
from dataclasses import dataclass

import numpy as np
import pandas as pd

from src.constants import SCORES_PATH
from src.data.scores import read_scores
from src.embeddings import load_embedding
from src.patients import Patients
from src.split import Split


@dataclass(frozen=True)
class Part:
    """One slice of the genes: their symbols, embeddings and, if known, scores for every patient."""

    genes: pd.Index
    X: np.ndarray
    Y: np.ndarray | None = None

    def __len__(self) -> int:
        return len(self.genes)


@dataclass(frozen=True)
class Dataset:
    """The joined data for one embedding. Build it with `Dataset.load`.

    - `train`, `test`: the fixed gene split. `valid` is set when a `fold` is given: that fold,
      taken out of `train`. Choose settings on `valid` and use `test` once, at the end.
    - `extra`: genes that cause a patient's disease but have no HPO terms, so no scores. Only
      embeddings (`X`), to predict their scores with a model trained on `train`.
    - `patients`: one row per column of `Y`, in the same order, with the causal `gene`, and
      `split` (train, test or extra: that of the causal gene), `fold` and `embedded` (the causal
      gene has an embedding). Patients of the `extra` split should not be used for training.
    - `dropped`: genes left out of each part because the embedding does not cover them.
    """

    embedding: str
    patients: pd.DataFrame
    train: Part
    test: Part
    extra: Part
    valid: Part | None
    dropped: dict[str, int]

    @staticmethod
    def load(
        embedding: str, fold: int | None = None, genes: Collection[str] | None = None
    ) -> "Dataset":
        """The data for one embedding (a name from `available_embeddings()`).

        With `fold` (0 to 4) the training genes of that fold become `valid`. With `genes`, only
        those genes are kept: pass the genes several embeddings share to compare them fairly.
        """
        split = Split.table()
        vectors = load_embedding(embedding)
        scores = read_scores(SCORES_PATH)

        patients = Patients.table().copy()
        patients["split"] = patients.gene.map(split.split).fillna("extra")
        patients["fold"] = patients.gene.map(split.fold).astype("Int64")
        patients["embedded"] = patients.gene.isin(vectors.index)
        missing = patients.index.difference(scores.columns)
        if len(missing):
            raise ValueError(f"scores lack {len(missing)} patients, e.g. {list(missing[:3])}")
        scores = scores.reindex(columns=patients.index)

        keep = vectors.index if genes is None else vectors.index.intersection(list(genes))
        dropped = {}

        def part(name: str, wanted: pd.Index, with_scores: bool = True) -> Part:
            wanted = wanted.sort_values()
            have = wanted[wanted.isin(keep)]
            dropped[name] = len(wanted) - len(have)
            if with_scores and not have.isin(scores.index).all():
                raise ValueError(f"scores lack {(~have.isin(scores.index)).sum()} annotated genes")
            return Part(
                have,
                vectors.loc[have].to_numpy(),
                scores.loc[have].to_numpy() if with_scores else None,
            )

        train_genes = split.index[split.split == "train"]
        valid = None
        if fold is not None:
            if fold not in set(split.fold.dropna()):
                raise ValueError(
                    f"fold must be one of {sorted(map(int, split.fold.dropna().unique()))}"
                )
            valid = part("valid", split.index[split.fold == fold])
            train_genes = split.index[(split.split == "train") & (split.fold != fold)]
        extra_genes = pd.Index(patients.gene[patients.split == "extra"].unique())
        return Dataset(
            embedding,
            patients,
            part("train", train_genes),
            part("test", split.index[split.split == "test"]),
            part("extra", extra_genes, with_scores=False),
            valid,
            dropped,
        )

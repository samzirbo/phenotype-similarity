"""Step 1: the dataset, i.e. the target scores, the patients and one gene embedding, joined.

A minimal stand-in for `Dataset.load()` of #8, enough to run the pipeline before that lands:

    data = Dataset.build("omics")
    data.scores       gene x patient   5,171 x 10,305   true scores, embedded genes only
    data.patients     patient          10,305 rows      `gene` (causal) and `observed` terms
    data.embedding    gene x dim       19,021 x 256     every embedded gene, scored or not

Genes without an embedding can't be predicted, so they leave the scores (97 for omics), and the
patients they cause can't be evaluated (`patients.evaluable` is False for them).
"""

from dataclasses import dataclass

import pandas as pd

from src.data.embeddings import load_embedding
from src.data.scores import read_scores
from src.patients import Patients


@dataclass(frozen=True)
class Dataset:
    embedding_name: str
    scores: pd.DataFrame
    patients: pd.DataFrame
    embedding: pd.DataFrame

    @staticmethod
    def build(embedding_name: str = "omics") -> "Dataset":
        embedding = load_embedding(embedding_name)
        scores = read_scores()
        scores = scores.loc[scores.index.isin(embedding.index)]
        patients = Patients.table()[["gene", "observed"]]
        patients = patients.loc[scores.columns]
        patients = patients.assign(evaluable=patients.gene.isin(scores.index))
        return Dataset(embedding_name, scores, patients, embedding)

    @property
    def genes(self) -> pd.Index:
        """The genes that have both scores and an embedding."""
        return self.scores.index

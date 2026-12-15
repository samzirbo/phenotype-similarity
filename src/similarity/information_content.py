"""Information content of HPO terms, estimated from the diseases annotated with them."""

import math
from collections import Counter
from functools import cache

import numpy as np
import pandas as pd

from src.annotations import Annotations
from src.ontology import Ontology


class IC:
    """Information content: `IC(term)`.

    IC(t) = -log p(t), with p(t) the fraction of diseases annotated with t or a descendant.
    Computed as log(N / n_t), the same value without the minus sign, so the root gets 0.0
    rather than -0.0. Terms no disease uses get the IC of a term used once.
    """

    @cache
    def __new__(cls, term: str) -> float:
        n_diseases, counts = IC.disease_counts()
        return math.log(n_diseases / max(counts[term], 1))

    @staticmethod
    @cache
    def disease_counts() -> tuple[int, Counter]:
        """Number of diseases, and for each term how many diseases it is implied for."""
        diseases = Annotations.diseases()
        counts = Counter(
            term
            for annotated in diseases
            for term in frozenset().union(*map(Ontology.ancestors, annotated))
        )
        return len(diseases), counts

    @staticmethod
    @cache
    def mica(t1: str, t2: str) -> str:
        """Most informative common ancestor of two terms."""
        return max(Ontology.ancestors(t1) & Ontology.ancestors(t2), key=IC)

    @staticmethod
    @cache
    def table() -> pd.Series:
        """Every HPO term -> its IC, sorted by term id: the row order of the score matrices.

        A float32 Series of 19,178 values (one per Phenotypic abnormality term), indexed by id:

            HP:0000002    1.663488    Abnormality of body height
            HP:0000003    5.055702    Multicystic kidney dysplasia
            ...
            HP:0000118    0.000000    Phenotypic abnormality (the root)
            ...
            HP:0001631    3.050603    Atrial septal defect
        """
        terms = sorted(Ontology.terms())
        return pd.Series(np.fromiter(map(IC, terms), np.float32, len(terms)), index=terms)

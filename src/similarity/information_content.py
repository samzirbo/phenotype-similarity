"""Information content of HPO terms, estimated from the diseases annotated with them."""

import math
from collections import Counter
from functools import cache

from src.data.hpo import disease_profiles, read_hpoa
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
        diseases = disease_profiles(read_hpoa())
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

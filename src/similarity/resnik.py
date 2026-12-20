"""Resnik similarity of HPO terms and term sets (Köhler et al. 2009)."""

from collections.abc import Collection

import pandas as pd

from src.similarity.information_content import IC
from src.similarity.matrices import one_sided


class Resnik:
    """Resnik similarity. `Resnik(a, b)` picks the method from its inputs: two terms go to
    `term_similarity`, two term sets to `similarity`."""

    def __new__(
        cls, query: str | Collection[str], target: str | Collection[str], symmetric: bool = True
    ) -> float:
        if isinstance(query, str) and isinstance(target, str):
            return Resnik.term_similarity(query, target)
        return Resnik.similarity(query, target, symmetric)

    @staticmethod
    def term_similarity(t1: str, t2: str) -> float:
        """IC of the most informative common ancestor."""
        return IC(IC.mica(t1, t2))

    @staticmethod
    def similarity(
        query: Collection[str], target: Collection[str], symmetric: bool = True
    ) -> float:
        """The average of sim(Q -> D) and sim(D -> Q) (Eq. 2), so target terms the query lacks
        also count: the mentors' score (best-match average, symmetric).

        With `symmetric=False`, only sim(Q -> D): each query term's best match in the target,
        averaged (Eq. 1).
        """
        if symmetric:
            one_way = Resnik.similarity(query, target, symmetric=False)
            return (one_way + Resnik.similarity(target, query, symmetric=False)) / 2
        best_matches = (max(Resnik.term_similarity(q, d) for d in target) for q in query)
        return sum(best_matches) / len(query)

    @staticmethod
    def scores(queries: pd.Series, targets: pd.Series, symmetric: bool = True) -> pd.DataFrame:
        """`similarity` of every query with every target at once: queries x targets.

        Computed with matrices (`src/similarity/matrices.py`); for the patients and genes that is
        10,305 x 5,268. Rounded to 5 decimals so that equal scores are exactly equal.
        """
        result = one_sided(queries, targets)
        if symmetric:
            result = (result + one_sided(targets, queries).T) / 2
        return pd.DataFrame(result.round(5), index=queries.index, columns=targets.index)

"""Resnik similarity of HPO terms and term sets (Köhler et al. 2009)."""

from collections.abc import Collection

from src.similarity.information_content import IC


class Resnik:
    """Resnik similarity. `Resnik(a, b)` picks the method from its inputs: two terms go to
    `term_similarity`, two term sets to `similarity`."""

    def __new__(
        cls, query: str | Collection[str], target: str | Collection[str], symmetric: bool = False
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
        query: Collection[str], target: Collection[str], symmetric: bool = False
    ) -> float:
        """sim(Q -> D): each query term's best match in the target, averaged (Eq. 1).

        With `symmetric`, the average of sim(Q -> D) and sim(D -> Q) (Eq. 2), so target terms
        the query lacks also count.
        """
        if symmetric:
            return (Resnik.similarity(query, target) + Resnik.similarity(target, query)) / 2
        best_matches = (max(Resnik.term_similarity(q, d) for d in target) for q in query)
        return sum(best_matches) / len(query)

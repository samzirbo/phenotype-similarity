"""Information content of HPO terms, estimated from the genes annotated with them."""

import math
from collections import Counter
from functools import cache

import numpy as np
import pandas as pd

from src.annotations import Annotations
from src.ontology import Ontology


class IC:
    """Information content: `IC(term)`.

    IC(t) = -log p(t), with p(t) the fraction of genes annotated with t or a descendant, over the
    5,269 gene profiles of `genes_to_phenotype.txt` (as in the mentors' scores). Computed as
    log(N / n_t), the same value without the minus sign, so the root gets 0.0 rather than -0.0.
    Terms no gene uses get the IC of a term used once; no score depends on them, since a MICA
    is always an ancestor of a gene term.
    """

    @cache
    def __new__(cls, term: str) -> float:
        n_genes, counts = IC.gene_counts()
        return math.log(n_genes / max(counts[term], 1))

    @staticmethod
    @cache
    def gene_counts() -> tuple[int, Counter]:
        """Number of genes, and for each term how many genes it is implied for."""
        genes = Annotations.gene_terms()
        counts = Counter(
            term
            for annotated in genes
            for term in frozenset().union(*map(Ontology.ancestors, annotated))
        )
        return len(genes), counts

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

            HP:0000002    1.193088    Abnormality of body height
            HP:0000003    3.934867    Multicystic kidney dysplasia
            ...
            HP:0000118    0.000000    Phenotypic abnormality (the root)
            ...
            HP:0001631    2.311928    Atrial septal defect
        """
        terms = sorted(Ontology.terms())
        return pd.Series(np.fromiter(map(IC, terms), np.float32, len(terms)), index=terms)

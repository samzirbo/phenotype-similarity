"""The HPO annotations: diseases and the genes that cause them, each as a set of terms."""

from functools import cache

import pandas as pd

from src.data.hpo import (
    disease_profiles,
    gene_profiles,
    read_genes_to_disease,
    read_genes_to_phenotype,
    read_hpoa,
)
from src.genes import GeneIds
from src.ontology import Ontology

NO_SYMBOL = "-"  # the pseudo-gene of `genes_to_phenotype.txt` for loci without a symbol


class Annotations:
    """Static access to the pinned HPO annotations; the files are read once, on first use."""

    @staticmethod
    @cache
    def hpoa() -> pd.DataFrame:
        """Disease -> term rows of `phenotype.hpoa`: phenotypic abnormalities, no negated rows."""
        return read_hpoa()

    @staticmethod
    @cache
    def diseases() -> pd.Series:
        """Disease id -> its set of terms."""
        return disease_profiles(Annotations.hpoa())

    @staticmethod
    @cache
    def links() -> pd.DataFrame:
        """Gene symbol -> disease id, for the diseases that have terms, with current symbols."""
        links = read_genes_to_disease()
        links["gene_symbol"] = links.gene_symbol.map(GeneIds.current)
        links = links[links.disease_id.isin(Annotations.diseases().index)]
        return links[["gene_symbol", "disease_id"]].drop_duplicates(ignore_index=True)

    @staticmethod
    @cache
    def gene_terms() -> pd.Series:
        """Gene symbol -> its terms in `genes_to_phenotype.txt`, as released.

        Phenotypic abnormality terms only, so 5,269 profiles with the pinned release. Symbols are
        left as released and the pseudo-gene `-` is kept: this is the set the IC counts over.
        """
        rows = read_genes_to_phenotype()
        return gene_profiles(rows[rows.hpo_id.isin(Ontology.terms())])

    @staticmethod
    @cache
    def genes() -> pd.Series:
        """Gene symbol -> its terms: the 5,268 genes we score, with current symbols.

        `gene_terms` without the pseudo-gene `-`.
        """
        genes = Annotations.gene_terms().drop(NO_SYMBOL, errors="ignore")
        genes.index = genes.index.map(GeneIds.current)
        if genes.index.has_duplicates:
            raise ValueError("two released symbols map to the same current symbol")
        return genes.rename_axis("gene_symbol").sort_index()

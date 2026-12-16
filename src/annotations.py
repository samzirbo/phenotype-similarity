"""The HPO annotations: diseases and the genes that cause them, each as a set of terms."""

from functools import cache

import pandas as pd

from src.data.hpo import disease_profiles, gene_profiles, read_genes_to_disease, read_hpoa
from src.genes import GeneIds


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
    def genes() -> pd.Series:
        """Gene symbol -> union of the terms of the diseases it causes."""
        links = read_genes_to_disease()
        links["gene_symbol"] = links.gene_symbol.map(GeneIds.current)
        return gene_profiles(links, Annotations.diseases())

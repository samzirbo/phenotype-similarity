"""The patients of the pinned phenopacket release, cleaned so that each one can be scored."""

from functools import cache

import pandas as pd

from src.data.phenopackets import read_patients
from src.genes import GeneIds
from src.ontology import Ontology


class Patients:
    """Static access to the pinned patients; the release is read once, on first use."""

    @staticmethod
    @cache
    def table() -> pd.DataFrame:
        """Patients with a causal gene and at least one term.

        Only observed terms are kept, obsolete ones replaced by their current term, and only
        Phenotypic abnormality terms (the ones the similarity can score).
        """
        patients = read_patients().drop(columns="excluded")
        patients["observed"] = patients.observed.map(
            lambda terms: frozenset(map(Ontology.current, terms)) & Ontology.terms()
        )
        patients["gene"] = patients.gene.map(GeneIds.current, na_action="ignore")
        return patients[patients.gene.notna() & (patients.observed.map(len) > 0)]

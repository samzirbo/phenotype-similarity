"""Patients as dense vectors: their HPO terms, propagated to ancestors, IC-weighted, reduced by SVD.

    terms        patient x HPO term   10,305 x 19,178   IC(t) if the patient has t or a descendant
    normalised   patient x HPO term   10,305 x 19,178   each row scaled to unit length
    Z            patient x component  10,305 x 256      `TruncatedSVD`, fitted on training patients

Propagating to ancestors makes related patients overlap even when their exact terms differ (two
heart defects share *Abnormal heart morphology*); the IC weight lets specific terms count more
than generic ones, as in the Resnik score itself.
"""

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import TruncatedSVD
from sklearn.preprocessing import normalize

from src.ontology import Ontology
from src.similarity import IC
from src.similarity.matrices import members


def ancestor_terms(term_sets: pd.Series) -> sparse.csr_array:
    """Set x HPO term, IC(t) where the set has t or one of its descendants.

    Columns follow `IC.table()` (19,178 terms). The same matrix as `ancestor_ic`, transposed.
    """
    ic = IC.table()
    ancestors = term_sets.map(lambda terms: frozenset().union(*map(Ontology.ancestors, terms)))
    return members(ancestors, ic.index).multiply(ic.to_numpy()[None, :]).tocsr()


class PatientFeatures:
    """Patient term sets -> `n_components` dense features. Fit on the training patients only.

    features = PatientFeatures(256).fit(patients.observed[train])
    Z = features.transform(patients.observed)   # patients x 256, a DataFrame
    """

    def __init__(self, n_components: int = 256, seed: int = 0):
        self.svd = TruncatedSVD(n_components, random_state=seed)

    def fit(self, term_sets: pd.Series) -> "PatientFeatures":
        self.svd.fit(normalize(ancestor_terms(term_sets)))
        return self

    def transform(self, term_sets: pd.Series) -> pd.DataFrame:
        Z = self.svd.transform(normalize(ancestor_terms(term_sets)))
        return pd.DataFrame(Z.astype(np.float32), index=term_sets.index)

    @property
    def explained_variance(self) -> float:
        """Fraction of the (normalised) term matrix's variance the components keep."""
        return float(self.svd.explained_variance_ratio_.sum())

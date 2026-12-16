"""The baseline pair model (approach C): gene embedding + patient terms -> similarity score.

    gene g ── embedding (omics, 256) ── standardise ──────────────── x_g ─┐
                                                                          ├─ x_gᵀ W z_p ── score
    patient p ── HPO terms ── ancestors, IC ── SVD (256) ── z_p ──────────┘

Every model of the pipeline has the same two calls, with labelled inputs and outputs:

    model.fit(Y)                      Y: DataFrame genes x patients (true scores, training part)
    model.predict(genes, patients)    -> DataFrame genes x patients (predicted scores)

so a test gene needs only its embedding and a new patient only their terms.
"""

import pandas as pd
from sklearn.preprocessing import StandardScaler

from src.models.bilinear import BilinearRidge
from src.models.patient_features import PatientFeatures


class BilinearBaseline:
    """Bilinear ridge on standardised gene embeddings and SVD patient features."""

    def __init__(
        self,
        embedding: pd.DataFrame,
        terms: pd.Series,
        alpha: float = 1e-4,
        n_components: int = 256,
    ):
        """`embedding`: gene symbol -> vector; `terms`: patient id -> set of observed terms."""
        self.embedding = embedding
        self.terms = terms
        self.genes_scaler = StandardScaler()
        self.patient_features = PatientFeatures(n_components)
        self.ridge = BilinearRidge(alpha)

    def gene_features(self, genes: pd.Index):
        return self.genes_scaler.transform(self.embedding.loc[genes].to_numpy())

    def fit(self, Y: pd.DataFrame) -> "BilinearBaseline":
        self.genes_scaler.fit(self.embedding.loc[Y.index].to_numpy())
        self.patient_features.fit(self.terms.loc[Y.columns])
        X = self.gene_features(Y.index)
        Z = self.patient_features.transform(self.terms.loc[Y.columns]).to_numpy()
        self.ridge.fit(X, Z, Y.to_numpy())
        return self

    def predict(self, genes: pd.Index, patients: pd.Index) -> pd.DataFrame:
        X = self.gene_features(genes)
        Z = self.patient_features.transform(self.terms.loc[patients]).to_numpy()
        return pd.DataFrame(self.ridge.predict(X, Z), index=genes, columns=patients)

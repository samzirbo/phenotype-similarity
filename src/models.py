"""The baseline: a bilinear model of a gene embedding and a patient embedding.

    X: genes x d          gene embeddings (e.g. omics, d = 256)
    Z: patients x k       patient embeddings (`src/patient_embedding.py`)
    Y: genes x patients   the true similarity scores

The score of gene g for patient p is bilinear in their embeddings:

    score(g, p) = x_g · W z_p + b · z_p

so a patient's weights over the gene embedding, w_p = W z_p, are a linear function of the
patient's phenotypes. It is fitted with two scikit-learn ridge regressions:

1. genes:    for every patient, a ridge from x_g to the patient's scores  -> weights w_p, b_p
2. patients: a ridge from z_p to those weights                            -> W, b

Step 2 is what lets the model score a patient it never saw: its weights come from its terms.
"""

import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler


class Bilinear:
    def __init__(self, alpha_genes: float = 3e3, alpha_patients: float = 1.0):
        self.alpha_genes = alpha_genes
        self.alpha_patients = alpha_patients

    def fit(self, X: np.ndarray, Z: np.ndarray, Y: np.ndarray) -> "Bilinear":
        self.scaler = StandardScaler().fit(X)
        genes = Ridge(self.alpha_genes).fit(self.scaler.transform(X), Y)
        weights = np.column_stack([genes.coef_, genes.intercept_])  # patients x (d + 1)
        self.patients = Ridge(self.alpha_patients).fit(Z, weights)
        return self

    def predict(self, X: np.ndarray, Z: np.ndarray) -> np.ndarray:
        """Genes x patients scores."""
        weights = self.patients.predict(Z)
        return self.scaler.transform(X) @ weights[:, :-1].T + weights[:, -1]

    def __repr__(self) -> str:
        return f"Bilinear(alpha_genes={self.alpha_genes:g}, alpha_patients={self.alpha_patients:g})"


MODELS = {"bilinear": Bilinear}

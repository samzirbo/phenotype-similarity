"""Bilinear ridge regression: score(gene, patient) = x_gᵀ W z_p, fitted in closed form.

    X   gene x gene feature            n_g x d     e.g. 3,400 x 257 (omics + bias)
    Z   patient x patient feature      n_p x k     e.g. 6,500 x 257 (SVD + bias)
    Y   gene x patient                 n_g x n_p   true scores
    W   gene feature x patient feature   d x k     the only parameters

    minimise  ||X W Zᵀ - Y||²  +  λ ||W||²

The bias columns (a 1 appended to every x and z) give W a gene bias, a patient bias and a global
mean. With the thin SVDs X = U_x S V_xᵀ and Z = U_z T V_zᵀ, setting the gradient to zero gives

    W = V_x M V_zᵀ,   M[i, j] = s_i t_j (U_xᵀ Y U_z)[i, j] / (s_i² t_j² + λ)

so the fit is two small SVDs and two matrix products, never the (d·k) x (d·k) system of ridge on
the Kronecker features x ⊗ z. `λ = alpha * (s_max t_max)²`, so `alpha` does not depend on scale.
"""

import numpy as np


def add_bias(features: np.ndarray) -> np.ndarray:
    """Append a column of ones: n x d -> n x (d + 1)."""
    return np.hstack([features, np.ones((len(features), 1), features.dtype)])


class BilinearRidge:
    """`fit(X, Z, Y)` then `predict(X, Z)`: genes x patients scores. Arrays in, arrays out."""

    def __init__(self, alpha: float = 1e-4):
        self.alpha = alpha

    def fit(self, X: np.ndarray, Z: np.ndarray, Y: np.ndarray) -> "BilinearRidge":
        X, Z = add_bias(X).astype(np.float64), add_bias(Z).astype(np.float64)
        U_x, s, V_xt = np.linalg.svd(X, full_matrices=False)  # n_g x d, d, d x d
        U_z, t, V_zt = np.linalg.svd(Z, full_matrices=False)  # n_p x k, k, k x k
        lam = self.alpha * (s[0] * t[0]) ** 2
        projected = U_x.T @ Y @ U_z  # d x k
        M = np.outer(s, t) * projected / (np.outer(s**2, t**2) + lam)
        self.W_ = V_xt.T @ M @ V_zt  # d x k
        return self

    def predict(self, X: np.ndarray, Z: np.ndarray) -> np.ndarray:
        """Genes x patients: x_gᵀ W z_p for every pair."""
        return (add_bias(X) @ self.W_ @ add_bias(Z).T).astype(np.float32)

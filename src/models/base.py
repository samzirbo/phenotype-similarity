"""The interface every model shares."""

from typing import Self

import numpy as np
from sklearn.base import BaseEstimator


class Model:
    """A supervised model that predicts targets `Y` from features `X`.

    A model sets its scikit-learn `estimator` in `__init__` (a single estimator or a whole
    pipeline); fitting and predicting are the same for all of them.
    """

    estimator: BaseEstimator

    def fit(self, X: np.ndarray, Y: np.ndarray) -> Self:
        """Learn from features `X` (samples x features) and targets `Y` (samples x targets)."""
        self.estimator.fit(X, Y)
        return self

    def predict(self, X: np.ndarray) -> np.ndarray:
        """Predicted targets (samples x targets) for features `X`."""
        return self.estimator.predict(X)

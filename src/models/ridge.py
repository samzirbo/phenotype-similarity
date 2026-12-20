"""Linear regression with an L2 penalty."""

from sklearn.linear_model import Ridge
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from src.models.base import Model


class RidgeRegression(Model):
    """Linear regression on standardized features, with an L2 penalty on the weights.

        ŷ = x · w + b,   minimizing  |y - ŷ|² + alpha · |w|²

    Every target (column of `Y`) gets its own weights, fitted independently of the others.
    """

    def __init__(self, alpha: float = 1e-4):
        self.estimator = Pipeline(
            [
                ("scale", StandardScaler()),
                ("ridge", Ridge(alpha=alpha)),
            ]
        )

"""Machine learning models with a shared `fit` / `predict` interface, one file per family.

from src.models import RidgeRegression

model = RidgeRegression(alpha=1.0).fit(X_train, Y_train)
Y_pred = model.predict(X_test)
"""

from src.models.base import Model
from src.models.ridge import RidgeRegression

__all__ = ["Model", "RidgeRegression"]

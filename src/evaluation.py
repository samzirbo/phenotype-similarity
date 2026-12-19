"""Metrics (#11) for predicted scores of held-out genes, genes x patients.

- Prediction quality: do the predicted scores match the true ones?
  `spearman` (per patient, over genes, averaged) and `rmse`.
- Diagnostic value: for each patient whose causal gene is held out, the rank of that gene among
  the held-out genes (1 is best). `top1`, `top15` and `median_rank`. Tied genes share their
  places: rank = 1 + #higher + #tied / 2, so constant scores do not count as a hit.

The oracle is the true scores used as the prediction: the best any model can do.
"""

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from src.dataset import Part


def spearman(pred: np.ndarray, true: np.ndarray) -> np.ndarray:
    """Per patient (column): Spearman correlation over genes; NaN where a column is constant."""
    rp, rt = rankdata(pred, axis=0), rankdata(true, axis=0)
    rp, rt = rp - rp.mean(0), rt - rt.mean(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (rp * rt).sum(0) / np.sqrt((rp**2).sum(0) * (rt**2).sum(0))


def causal_ranks(pred: np.ndarray, genes: pd.Index, causal: pd.Series) -> pd.Series:
    """Patient -> rank of its causal gene among `genes`, for patients whose gene is in `genes`.

    `pred` is genes x patients, its columns in the order of `causal` (patient -> causal gene).
    """
    keep = causal.isin(genes).to_numpy()
    cols = np.flatnonzero(keep)
    own = pred[genes.get_indexer(causal[keep]), cols]
    higher = (pred[:, cols] > own).sum(0)
    tied = (pred[:, cols] == own).sum(0) - 1
    return pd.Series(1 + higher + tied / 2, index=causal.index[keep])


def evaluate(pred: np.ndarray, part: Part, causal: pd.Series) -> dict:
    """The metrics of `pred` (scores for the genes of `part`) against `part.Y`."""
    ranks = causal_ranks(pred, part.genes, causal)
    return {
        "spearman": pd.Series(spearman(pred, part.Y)).mean(),
        "rmse": np.sqrt(((pred - part.Y) ** 2).mean()),
        "top1": (ranks <= 1).mean(),
        "top15": (ranks <= 15).mean(),
        "median_rank": ranks.median(),
        "patients": len(ranks),
        "genes": len(part),
    }

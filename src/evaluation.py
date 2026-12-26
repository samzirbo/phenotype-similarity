"""Metrics for predicted scores (genes x patients), and their 95% interval over folds.

- Prediction quality: `fit_metrics`, Spearman (per patient over genes, averaged) and RMSE.
- Diagnostic value: `causal_ranks` gives each patient the rank of their causal gene among the
  candidate genes (1 is best; tied genes share their places, rank = 1 + #higher + #tied / 2).
  `rank_metrics` turns ranks into top-k, median rank and MRR, either over patients or over
  causal genes. Per causal gene, each gene first gets its own value from its patients (share
  in the top k, median rank, mean 1 / rank), then genes are averaged, so a gene with 400
  patients counts as much as a gene with one.
"""

import numpy as np
import pandas as pd
from scipy.stats import rankdata, t

TOP_K = (1, 15, 50)


def fit_metrics(pred: np.ndarray, true: np.ndarray) -> dict[str, float]:
    """Spearman per patient (over genes, averaged) and RMSE, for genes x patients arrays."""
    rp, rt = rankdata(pred, axis=0), rankdata(true, axis=0)
    rp, rt = rp - rp.mean(0), rt - rt.mean(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        rho = (rp * rt).sum(0) / np.sqrt((rp**2).sum(0) * (rt**2).sum(0))
    return {"spearman": np.nanmean(rho), "rmse": np.sqrt(((pred - true) ** 2).mean())}


def causal_ranks(pred: pd.DataFrame, causal: pd.Series) -> pd.Series:
    """Patient -> rank of their causal gene among the rows of `pred` (genes x patients).

    `causal` is patient -> causal gene; patients whose gene is not a row of `pred` are left out.
    """
    causal = causal[causal.isin(pred.index)]
    scores = pred[causal.index].to_numpy()
    own = scores[pred.index.get_indexer(causal), np.arange(len(causal))]
    higher = (scores > own).sum(axis=0)
    tied = (scores == own).sum(axis=0) - 1
    return pd.Series(1 + higher + tied / 2, index=causal.index, name="rank")


def rank_metrics(ranks: pd.Series, causal: pd.Series, by: str = "patient") -> dict[str, float]:
    """Top-k, median rank and MRR of `causal_ranks`, over patients or over causal genes (`by`)."""
    table = pd.DataFrame({f"top{k}": ranks <= k for k in TOP_K})
    table["rank"] = ranks
    table["rr"] = 1 / ranks
    if by == "gene":
        table = table.groupby(causal[ranks.index]).agg(
            {**{f"top{k}": "mean" for k in TOP_K}, "rank": "median", "rr": "mean"}
        )
    return {
        **{f"top{k}": table[f"top{k}"].mean() for k in TOP_K},
        "median_rank": table["rank"].median(),
        "mrr": table["rr"].mean(),
    }


def interval(values: pd.DataFrame) -> pd.DataFrame:
    """Mean and 95% interval (Student t) of every column, over the rows (one row per fold)."""
    n = len(values)
    half = t.ppf(0.975, n - 1) * values.std() / np.sqrt(n)
    return pd.DataFrame(
        {"mean": values.mean(), "low": values.mean() - half, "high": values.mean() + half}
    )

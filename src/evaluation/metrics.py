"""Metrics of #11, comparing predicted scores with the true ones on the same genes and patients.

Inputs are genes x patients DataFrames with the same labels: `pred` (a model) and `true` (the
target scores, which are also the oracle: ranking genes by them is the best any model can do).

    prediction quality    spearman   per patient: rank genes like the true scores do?   mean
                          rmse       over every gene-patient pair
    diagnostic value      top_k      causal gene among the k best-scored genes           mean
                          rank       position of the causal gene, 1 = best               median

**Ties.** The true scores tie often (the causal gene shares its score with another gene for ~43%
of patients), predictions almost never do. A tied causal gene could be anywhere in its tie group,
so every diagnostic metric counts the group as a uniform draw:

    above = genes scoring strictly higher, tied = genes with the same score (causal gene included)
    rank   = above + (tied + 1) / 2                 the average rank (scipy `rankdata` "average")
    top_k  = clip((k - above) / tied, 0, 1)         the chance a random order puts it in the top k

With no ties both reduce to the usual rank and hit. `ranks(..., ties="min")` and `"max"` give the
optimistic and pessimistic ranks, to show how much ties matter for the oracle.

**Per gene.** A few genes have hundreds of patients (STXBP1: 351), so patient averages can hinge
on one gene. The `gene_` metrics first average each gene's patients, then take the mean (top-k) or
median (rank) over genes, so every gene counts once.
"""

import numpy as np
import pandas as pd
from scipy.stats import rankdata


def causal_position(scores: pd.DataFrame, causal: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    """For each patient (column), how many genes score above and equal to its causal gene.

    `causal`: patient id -> causal gene, which must be a row of `scores`. Returns two arrays of
    length n_patients: `above` and `tied` (tied counts the causal gene itself, so it is >= 1).
    """
    values = scores.to_numpy()
    rows = scores.index.get_indexer(causal.loc[scores.columns])
    if (rows < 0).any():
        raise ValueError("every patient's causal gene must be among the scored genes")
    own = values[rows, np.arange(values.shape[1])]
    return (values > own).sum(axis=0), (values == own).sum(axis=0)


def ranks(scores: pd.DataFrame, causal: pd.Series, ties: str = "average") -> pd.Series:
    """Patient id -> rank of its causal gene: `average`, `min` (optimistic) or `max` (pessimistic)."""
    above, tied = causal_position(scores, causal)
    rank = {"min": above + 1, "max": above + tied, "average": above + (tied + 1) / 2}[ties]
    return pd.Series(rank, index=scores.columns, name="rank")


def top_k(scores: pd.DataFrame, causal: pd.Series, k: int) -> pd.Series:
    """Patient id -> expected hit: the chance the causal gene is in the top k, ties drawn at random."""
    above, tied = causal_position(scores, causal)
    return pd.Series(np.clip((k - above) / tied, 0, 1), index=scores.columns, name=f"top_{k}")


def spearman(pred: pd.DataFrame, true: pd.DataFrame) -> pd.Series:
    """Patient id -> Spearman correlation of predicted and true scores over the genes."""
    a = rankdata(pred.to_numpy(), axis=0)
    b = rankdata(true.loc[pred.index, pred.columns].to_numpy(), axis=0)
    a, b = a - a.mean(axis=0), b - b.mean(axis=0)
    with np.errstate(invalid="ignore"):  # a patient whose true scores are all equal -> NaN
        r = (a * b).sum(axis=0) / np.sqrt((a**2).sum(axis=0) * (b**2).sum(axis=0))
    return pd.Series(r, index=pred.columns, name="spearman")


def rmse(pred: pd.DataFrame, true: pd.DataFrame) -> float:
    diff = pred.to_numpy() - true.loc[pred.index, pred.columns].to_numpy()
    return float(np.sqrt(np.mean(diff**2)))


def evaluate(
    pred: pd.DataFrame, true: pd.DataFrame, causal: pd.Series, ks: tuple[int, ...] = (1, 15)
) -> dict[str, float]:
    """All metrics of one prediction, as one flat dict (one row of a results table): patient
    averages, then the same per gene.

    `pred` and `true`: genes x patients, where the genes are the candidates every patient's
    causal gene is ranked among. The oracle is `evaluate(true, true, causal)`.
    """
    genes = causal.loc[pred.columns]
    hits = {k: top_k(pred, causal, k) for k in ks}
    rank = ranks(pred, causal)
    return {
        "spearman": float(spearman(pred, true).mean()),
        "rmse": rmse(pred, true),
        **{f"top_{k}": float(hit.mean()) for k, hit in hits.items()},
        "median_rank": float(rank.median()),
        **{f"gene_top_{k}": float(hit.groupby(genes).mean().mean()) for k, hit in hits.items()},
        "gene_median_rank": float(rank.groupby(genes).median().median()),
        "n_genes": len(pred.index),
        "n_patients": len(pred.columns),
    }

"""Pooled diagnostics from the all-CV ranks saved by src.experiment."""

import numpy as np
import pandas as pd

from src.evaluation import TOP_K, rank_metrics

SOURCES = ("model", "random", "oracle")
LIMITS = (5, 10, 20, 50, 100)


def frequency_report(patients: pd.DataFrame, limits=LIMITS) -> pd.DataFrame:
    """Keep all patients of genes occurring at most N times. Never rerank candidates."""
    counts = patients.groupby("gene")["gene"].transform("size")
    rows = []
    for limit in (None, *dict.fromkeys(limits)):
        if limit is not None and limit < 1:
            raise ValueError("Frequency limits must be positive")
        cohort = patients if limit is None else patients[counts <= limit]
        for source in SOURCES:
            for by in ("patient", "gene"):
                rows.append(
                    {
                        "max_patients_per_gene": "all" if limit is None else str(limit),
                        "patients": len(cohort),
                        "causal_genes": cohort.gene.nunique(),
                        "scores": source,
                        "by": by,
                        **rank_metrics(cohort[source], cohort.gene, by),
                    }
                )
    return pd.DataFrame(rows)


def top_k_curves(patients: pd.DataFrame, max_k: int = 100) -> pd.DataFrame:
    """Cumulative recovery using the same midrank cutoffs as rank_metrics."""
    if max_k < 1 or patients.empty:
        raise ValueError("Expected a positive max_k and at least one patient")
    k = np.arange(1, max_k + 1)
    rows = []
    sizes = patients.groupby("gene")["gene"].transform("size")
    for source in SOURCES:
        # A midrank of 1.5 first counts as a hit at k=2.
        first_hit = np.ceil(patients[source].clip(upper=max_k + 1)).astype(int)
        for by, weights in (("patient", np.ones(len(patients))), ("gene", 1 / sizes)):
            hits = np.bincount(first_hit, weights=weights, minlength=max_k + 1)
            rate = hits[1 : max_k + 1].cumsum() / weights.sum()
            rows.append(pd.DataFrame({"scores": source, "by": by, "k": k, "recovery": rate}))
    return pd.concat(rows, ignore_index=True)


def gene_report(patients: pd.DataFrame) -> pd.DataFrame:
    """One row per causal gene and score source, using the original all-CV ranks.

    Hit shares are undefined when a source has no hits. The exclusion rate removes
    patients of one gene from the pooled metric without changing any candidate list.
    """
    groups = patients.groupby("gene")
    counts = groups.size()
    remaining = (len(patients) - counts).replace(0, np.nan)
    reports = []
    for source in SOURCES:
        ranks = patients[source]
        report = pd.DataFrame(
            {
                "scores": source,
                "patients": counts,
                "patient_share": counts / len(patients),
                "median_rank": groups[source].median(),
                "mrr": (1 / ranks).groupby(patients.gene).mean(),
            }
        )
        for k in TOP_K:
            hits = (ranks <= k).groupby(patients.gene).sum()
            total = hits.sum()
            report[f"top{k}_hits"] = hits
            report[f"top{k}"] = hits / counts
            report[f"top{k}_hit_share"] = hits / total if total else np.nan
            report[f"top{k}_excluding_gene"] = (total - hits) / remaining
        reports.append(report.sort_values("patients", ascending=False, kind="stable"))
    return pd.concat(reports).reset_index()

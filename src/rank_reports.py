"""Pooled diagnostics from the all-CV ranks saved by src.experiment."""

import pandas as pd

from src.evaluation import rank_metrics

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

"""Run with uv run python scripts/report_ranks.py results/ridge-omics --limits 5 10 20."""

import argparse
from pathlib import Path

import pandas as pd

from src.rank_reports import LIMITS, SOURCES, frequency_report


def main():
    parser = argparse.ArgumentParser(description="Analyze pooled all-CV ranks without retraining.")
    parser.add_argument("run", type=Path, help="Results directory containing per_patient.csv")
    parser.add_argument(
        "--limits",
        nargs="+",
        type=int,
        default=LIMITS,
        help="Inclusive maximum patients per causal gene (default 5 10 20 50 100)",
    )
    args = parser.parse_args()
    patients = pd.read_csv(
        args.run / "per_patient.csv", index_col="patient_id", keep_default_na=False
    )
    if not patients.index.is_unique or patients.gene.eq("").any():
        parser.error("Expected one row per patient with a causal gene")
    ranks = patients[list(SOURCES)].apply(pd.to_numeric)
    if not (ranks.ge(1) & ranks.lt(float("inf"))).all().all():
        parser.error("Expected finite ranks of at least one")
    patients[list(SOURCES)] = ranks
    report = frequency_report(patients, args.limits)
    report.to_csv(args.run / "frequency.csv", index=False)
    print(report.query("scores == 'model' and by == 'patient'").to_string(index=False))


if __name__ == "__main__":
    main()

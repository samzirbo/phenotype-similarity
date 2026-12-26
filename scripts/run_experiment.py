"""Cross-validate the ridge baseline on one embedding and save the results.

    uv run python scripts/run_experiment.py omics

Writes `results/<name>/`: `folds.csv` (every metric per fold), `summary.csv` (mean and 95%
interval over the folds) and `per_patient.csv` (each patient's causal-gene rank among all
cross-validation genes, for the model, random and the oracle). The test set is not used.
"""

import json
import time
from typing import Annotated

import typer

from src.constants import ROOT
from src.experiment import cross_validate, summarize
from src.models import RidgeRegression
from src.utils import console

app = typer.Typer(add_completion=False)


@app.command()
def main(
    embedding: Annotated[str, typer.Argument(help="Embedding name, e.g. omics.")] = "omics",
    alpha: Annotated[float, typer.Option(help="Ridge penalty.")] = 1e-4,
    name: Annotated[
        str | None, typer.Option(help="Results folder, default ridge-<embedding>.")
    ] = None,
) -> None:
    """Run the five folds, evaluate, and save to results/<name>/."""
    start = time.time()
    folds, per_patient = cross_validate(embedding, lambda: RidgeRegression(alpha=alpha))
    summary = summarize(folds)

    out = ROOT / "results" / (name or f"ridge-{embedding}")
    out.mkdir(parents=True, exist_ok=True)
    folds.to_csv(out / "folds.csv", index=False)
    summary.to_csv(out / "summary.csv", index=False)
    per_patient.to_csv(out / "per_patient.csv")
    (out / "config.json").write_text(json.dumps({"embedding": embedding, "alpha": alpha}) + "\n")

    held_out = summary[(summary.genes == "fold") & (summary.metric.isin(["top15", "median_rank"]))]
    console.print(held_out.pivot(index=["scores", "by"], columns="metric", values="mean").round(3))
    console.print(f"saved {out} in {time.time() - start:.0f}s")


if __name__ == "__main__":
    app()

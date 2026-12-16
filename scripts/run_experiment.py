"""Command line for one experiment: `uv run python scripts/run_experiment.py --help`."""

from typing import Annotated

import pandas as pd
import typer
from rich.table import Table

from src.pipeline.dataset import Dataset
from src.pipeline.experiment import MODELS, Config, run
from src.utils import console

EXAMPLES = """[bold]Examples[/]

  [cyan]uv run python scripts/run_experiment.py[/]                     bilinear on omics, 5-fold CV

  [cyan]uv run python scripts/run_experiment.py --alpha 1e-5 1e-4[/]   one run per alpha

  [cyan]uv run python scripts/run_experiment.py --alpha 1e-5 --test[/]  final numbers on the test genes"""

app = typer.Typer(add_completion=False, rich_markup_mode="rich")


def show(name: str, summary: pd.DataFrame) -> None:
    """One row per metric, one column for the model and one for the oracle (mean ± std)."""
    summary = summary.drop(columns=["n_genes", "n_patients"], level=0)
    if summary.columns.nlevels > 1:  # cross-validation: mean ± std over folds
        mean, std = summary.xs("mean", axis=1, level=1), summary.xs("std", axis=1, level=1)
        cells = mean.map("{:.3f}".format) + " ± " + std.map("{:.3f}".format)
    else:
        cells = summary.map("{:.3f}".format)
    table = Table(title=name, title_justify="left")
    table.add_column("metric")
    for scores in cells.index:
        table.add_column(scores, justify="right")
    for metric in cells.columns:
        table.add_row(metric, *cells[metric])
    console.print(table)


@app.command(epilog=EXAMPLES)
def main(
    model: Annotated[str, typer.Option(help=f"One of {list(MODELS)}.")] = "bilinear",
    embedding: Annotated[str, typer.Option(help="Gene embedding.")] = "omics",
    alpha: Annotated[list[float] | None, typer.Option(help="Ridge strength(s).")] = None,
    folds: Annotated[int, typer.Option(help="Cross-validation folds.")] = 5,
    seed: Annotated[int, typer.Option(help="Seed of the gene split.")] = 0,
    test: Annotated[bool, typer.Option("--test", help="Evaluate on the test genes.")] = False,
) -> None:
    """Build the dataset, split it, train, evaluate and save to [bold]results/<run>/[/]."""
    data = Dataset.build(embedding)
    for a in alpha or [1e-4]:
        config = Config(model, {"alpha": a}, embedding, folds, seed, test=test)
        name = f"{model}-{embedding}-alpha{a:g}" + ("-test" if test else "")
        with console.status(f"  {name}"):
            summary = run(config, name, data)
        show(name, summary)


if __name__ == "__main__":
    app()

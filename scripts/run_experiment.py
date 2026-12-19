"""Cross-validate a model on one embedding and save the metrics to results/<model>-<embedding>/."""

from enum import Enum
from typing import Annotated

import typer

from src.experiment import cross_validate, save, summary, test
from src.models import MODELS
from src.utils import console

Model = Enum("Model", {name: name for name in MODELS})

app = typer.Typer(
    add_completion=False,
    epilog="[b]Examples[/]\n\n"
    "uv run python scripts/run_experiment.py                 bilinear on omics\n\n"
    "uv run python scripts/run_experiment.py bilinear -e string_gnn\n\n"
    "uv run python scripts/run_experiment.py bilinear --test  also score the test genes, once",
    rich_markup_mode="rich",
)


@app.command()
def main(
    model: Annotated[Model, typer.Argument(help="Model from src/models.py.")] = Model.bilinear,
    embedding: Annotated[str, typer.Option("-e", "--embedding")] = "omics",
    with_test: Annotated[bool, typer.Option("--test", help="Also score the test genes.")] = False,
) -> None:
    """Cross-validate a model on one embedding and save the metrics to results/."""
    estimator = MODELS[model.value]()
    table = cross_validate(estimator, embedding)
    name = f"{model.value}-{embedding}"
    save(table, name, model=repr(estimator), embedding=embedding)
    console.print(summary(table).round(3))
    if with_test:
        result = test(estimator, embedding).set_index("model").T
        result.to_csv(f"results/{name}/test.csv")
        console.print("[b]test genes[/]", result.round(3))
    console.print(f"saved results/{name}/")


if __name__ == "__main__":
    app()

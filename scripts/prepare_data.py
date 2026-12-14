"""Command line for preparing the data files: `uv run python scripts/prepare_data.py --help`."""

from enum import Enum
from typing import Annotated

import typer

from src.data.prepare import STEPS, prepare
from src.utils import console

Step = Enum("Step", {name: name for name in STEPS}, type=str)

EXAMPLES = """[bold]Examples[/]

  [cyan]uv run python scripts/prepare_data.py[/]            every step, skipping files already there

  [cyan]uv run python scripts/prepare_data.py hpo[/]        only the HPO files

  [cyan]uv run python scripts/prepare_data.py phenopackets[/]  only the phenopackets

  [cyan]uv run python scripts/prepare_data.py scores[/]      only the patient x gene scores
  [cyan]uv run python scripts/prepare_data.py hgnc gagneur[/]  gene IDs and Gagneur embeddings

  [cyan]uv run python scripts/prepare_data.py --force[/]    redo even if present"""

app = typer.Typer(add_completion=False, rich_markup_mode="rich")


@app.command(epilog=EXAMPLES)
def main(
    steps: Annotated[
        list[Step] | None,
        typer.Argument(help="Steps to run (default: all).", show_default=False),
    ] = None,
    force: Annotated[
        bool, typer.Option("--force", "-f", help="Redo steps whose files exist.")
    ] = False,
) -> None:
    """Download the raw data into [bold]data/raw/[/] and compute [bold]data/processed/[/]."""
    try:
        prepare([s.value for s in steps] if steps else None, force=force)
    except OSError as error:
        console.print(f"[red]Failed:[/] {error}")
        raise typer.Exit(1) from error


if __name__ == "__main__":
    app()

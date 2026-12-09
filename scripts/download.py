"""Command line for downloading the data files: `uv run python scripts/download.py --help`."""

from enum import Enum
from typing import Annotated

import typer

from src.data.download import SOURCES, download
from src.utils import console

Source = Enum("Source", {name: name for name in SOURCES}, type=str)

EXAMPLES = """[bold]Examples[/]

  [cyan]uv run python scripts/download.py[/]            every source, skipping files already there

  [cyan]uv run python scripts/download.py hpo[/]        only the HPO files

  [cyan]uv run python scripts/download.py phenopackets[/]  only the phenopackets

  [cyan]uv run python scripts/download.py --force[/]    download again even if present"""

app = typer.Typer(add_completion=False, rich_markup_mode="rich")


@app.command(epilog=EXAMPLES)
def main(
    sources: Annotated[
        list[Source] | None,
        typer.Argument(help="Sources to download (default: all).", show_default=False),
    ] = None,
    force: Annotated[
        bool, typer.Option("--force", "-f", help="Download again even if the files exist.")
    ] = False,
) -> None:
    """Download the project's data files into [bold]data/raw/[/]."""
    try:
        download([s.value for s in sources] if sources else None, force=force)
    except OSError as error:
        console.print(f"[red]Download failed:[/] {error}")
        raise typer.Exit(1) from error


if __name__ == "__main__":
    app()

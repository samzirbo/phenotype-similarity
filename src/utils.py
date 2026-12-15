"""Terminal output shared by scripts: one console, coloured status lines and progress bars."""

from rich.console import Console
from rich.progress import (
    BarColumn,
    DownloadColumn,
    Progress,
    TextColumn,
    TimeRemainingColumn,
    TransferSpeedColumn,
)

console = Console()

STATUS_STYLES = {"downloaded": "green", "computed": "green", "skipped": "dim", "failed": "red"}


def status(state: str, message: str) -> None:
    """One aligned, coloured line, e.g. `downloaded  hp.json`."""
    console.print(f"  [{STATUS_STYLES.get(state, 'default')}]{state:<10}[/] {message}")


def download_progress() -> Progress:
    """Progress bar for a byte transfer: name, bar, size, speed, time left. Cleared when done."""
    return Progress(
        TextColumn("  {task.description:<24}"),
        BarColumn(),
        DownloadColumn(),
        TransferSpeedColumn(),
        TimeRemainingColumn(),
        console=console,
        transient=True,
    )

"""The steps that turn the pinned releases into the project's data: downloads, then scores."""

from pathlib import Path

from src.annotations import Annotations
from src.constants import SCORES_PATH
from src.data.download import SOURCES
from src.data.scores import save_scores
from src.patients import Patients
from src.similarity import Resnik
from src.utils import console, status


def compute_scores(force: bool = False, path: Path = SCORES_PATH) -> None:
    """One-sided Resnik score of every patient with every gene, saved genes x patients."""
    if path.exists() and not force:
        status("skipped", path.name)
        return
    with console.status("  computing 10,305 patients x 5,268 genes"):
        scores = Resnik.scores(Patients.table().observed, Annotations.genes()).T
    save_scores(path, scores.to_numpy(), scores.index, scores.columns)
    status("computed", f"{path.name}  ({scores.shape[0]:,} genes x {scores.shape[1]:,} patients)")


STEPS = {**SOURCES, "scores": compute_scores}


def prepare(steps: list[str] | None = None, force: bool = False) -> None:
    """Run the given steps, or all of them, in the order of `STEPS`."""
    for name in steps or STEPS:
        console.rule(f"[bold]{name}", align="left")
        STEPS[name](force=force)

"""Read and write the target similarity scores: one row per gene, one column per patient."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from src.constants import HPO_VERSION, PHENOPACKETS_VERSION, SCORES_PATH

"""Currently, the program cannot automatically detect changes to the scoring algorithm itself.
    It relies on us incrementing that version whenever we change the calculation.
    Any change requires e.g. symmetric-gene-ic-v1 -> symmetric-gene-ic-v2 OR new-implementation-v2"""
SCORE_VERSION = f"symmetric-gene-ic-v1/{HPO_VERSION}/{PHENOPACKETS_VERSION}"


def scores_current(path: Path) -> bool:
    """Check the target definition without decompressing the score matrix."""
    with np.load(path) as archive:
        return bool(archive.get("version") == SCORE_VERSION)


def save_scores(path: Path, scores: np.ndarray, genes, patients) -> None:
    """Save a genes x patients matrix with its row and column labels in one compressed file."""
    scores = np.asarray(scores, dtype=np.float32)
    if scores.shape != (len(genes), len(patients)):
        raise ValueError(
            f"scores are {scores.shape}, but {len(genes)} genes x {len(patients)} patients"
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent) as directory:
        temporary = Path(directory) / "scores.npz"
        np.savez_compressed(
            temporary,
            version=SCORE_VERSION,
            scores=scores,
            genes=np.asarray(genes, dtype=str),
            patients=np.asarray(patients, dtype=str),
        )
        temporary.replace(path)


def read_scores(path: Path = SCORES_PATH) -> pd.DataFrame:
    """Gene symbol x patient id -> score (float32): 5,268 x 10,305 with the pinned releases."""
    if not path.exists():
        raise FileNotFoundError(
            f"{path} is missing: run `uv run python scripts/prepare_data.py scores`"
        )
    with np.load(path) as archive:
        if archive.get("version") != SCORE_VERSION:
            raise ValueError(
                f"{path} uses an outdated target. Run `uv run python scripts/prepare_data.py "
                "hpo scores` to rebuild it."
            )
        scores, genes, patients = archive["scores"], archive["genes"], archive["patients"]
    return pd.DataFrame(
        scores, index=pd.Index(genes, name="gene"), columns=pd.Index(patients, name="patient_id")
    )

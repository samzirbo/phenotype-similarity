"""Download raw data and embeddings, and prepare the gene IDs and similarity scores."""

from pathlib import Path
from urllib.request import urlopen

from huggingface_hub import snapshot_download

from src.annotations import Annotations
from src.constants import (
    GAGNEUR_DIR,
    GAGNEUR_FILES,
    GAGNEUR_URL,
    GENE_IDS_PATH,
    HGNC_DIR,
    HGNC_URL,
    HPO_DIR,
    HPO_FILES,
    HPO_RELEASE_URL,
    HUB_DIR,
    HUB_REPO,
    HUB_REVISION,
    PHENOPACKETS_DIR,
    PHENOPACKETS_RELEASE_URL,
    SCORES_PATH,
)
from src.data.hgnc import read_hgnc
from src.data.scores import save_scores, scores_current
from src.patients import Patients
from src.similarity import Resnik
from src.utils import console, download_progress, status


def download_file(url: str, path: Path, force: bool = False) -> None:
    """Download `url` to `path`, skipping files that exist unless `force`.

    Writes to a `.part` file first, so a failed download never leaves half a file behind.
    """
    if path.exists() and not force:
        status("skipped", path.name)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".part")
    try:
        with urlopen(url, timeout=60) as response, open(partial, "wb") as out:
            size = int(response.headers.get("Content-Length") or 0) or None
            with download_progress() as progress:
                task = progress.add_task(path.name, total=size)
                while chunk := response.read(1 << 16):
                    out.write(chunk)
                    progress.advance(task, len(chunk))
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)
    status("downloaded", path.name)


def download_hpo(force: bool = False) -> None:
    """The HPO ontology and annotation files of the pinned release."""
    for name in HPO_FILES:
        download_file(f"{HPO_RELEASE_URL}/{name}", HPO_DIR / name, force)


def download_phenopackets(force: bool = False) -> None:
    """The phenopacket-store release: one zip with a JSON file per patient."""
    name = "all_phenopackets.zip"
    download_file(f"{PHENOPACKETS_RELEASE_URL}/{name}", PHENOPACKETS_DIR / name, force)


def compute_scores(force: bool = False, path: Path = SCORES_PATH) -> None:
    """Symmetric Resnik score of every patient with every gene, saved genes x patients."""
    if path.exists() and not force and scores_current(path):
        status("skipped", path.name)
        return
    with console.status("  computing 10,305 patients x 5,268 genes"):
        scores = Resnik.scores(Patients.table().observed, Annotations.genes()).T
    save_scores(path, scores.to_numpy(), scores.index, scores.columns)
    status("computed", f"{path.name}  ({scores.shape[0]:,} genes x {scores.shape[1]:,} patients)")


def download_hgnc(force: bool = False) -> None:
    """Build the shared gene ID table from the HGNC complete set, unless it is already there."""
    if GENE_IDS_PATH.exists() and not force:
        status("skipped", GENE_IDS_PATH.name)
        return
    path = HGNC_DIR / "hgnc_complete_set.txt"
    download_file(HGNC_URL, path, force)
    GENE_IDS_PATH.parent.mkdir(parents=True, exist_ok=True)
    read_hgnc(path).to_csv(GENE_IDS_PATH, sep="\t", index=False)
    status("downloaded", f"{GENE_IDS_PATH.name} (built from HGNC)")


def download_gagneur(force: bool = False) -> None:
    """The Gagneur lab embeddings (Brechtmann et al. 2023)."""
    for name in GAGNEUR_FILES.values():
        download_file(f"{GAGNEUR_URL}/{name}", GAGNEUR_DIR / name, force)


def download_hub(force: bool = False) -> None:
    """Every embedding set of the Gene Embedding Hub (about 4 GB). Resumes if interrupted."""
    try:
        snapshot_download(
            HUB_REPO,
            repo_type="dataset",
            revision=HUB_REVISION,
            allow_patterns="data/embeddings/*",
            local_dir=HUB_DIR,
            force_download=force,
        )
    except Exception as error:  # its network errors are not all OSError, which callers expect
        raise OSError(f"Gene Embedding Hub: {error}") from error
    status("downloaded", "Gene Embedding Hub")


STEPS = {
    "hpo": download_hpo,
    "phenopackets": download_phenopackets,
    "hgnc": download_hgnc,
    "scores": compute_scores,
    "gagneur": download_gagneur,
    "hub": download_hub,
}


def prepare(steps: list[str] | None = None, force: bool = False) -> None:
    """Run the given steps, or all of them, in the order of `STEPS`."""
    for name in steps or STEPS:
        console.rule(f"[bold]{name}", align="left")
        STEPS[name](force=force)

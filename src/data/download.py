"""Download the raw data files into data/raw/: one function per source, `download` runs several."""

from pathlib import Path
from urllib.request import urlopen

from src.constants import (
    HPO_DIR,
    HPO_FILES,
    HPO_RELEASE_URL,
    PHENOPACKETS_DIR,
    PHENOPACKETS_RELEASE_URL,
)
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


SOURCES = {"hpo": download_hpo, "phenopackets": download_phenopackets}


def download(sources: list[str] | None = None, force: bool = False) -> None:
    """Download the given sources, or all of them."""
    for name in sources or SOURCES:
        console.rule(f"[bold]{name}", align="left")
        SOURCES[name](force=force)

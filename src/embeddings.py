"""Load any gene embedding as a genes x dimensions table keyed by gene symbol.

from src.embeddings import load_embedding
omics = load_embedding("omics")   # omics.loc["BRCA1"] is the gene's vector
"""

from pathlib import Path

import numpy as np
import pandas as pd

from src.constants import GAGNEUR_DIR, GAGNEUR_FILES, HUB_DIR
from src.genes import GeneIds


def hub_sets() -> dict[str, Path]:
    """Gene Embedding Hub id -> its directory, for the sets downloaded so far."""
    return {
        p.parent.name: p.parent for p in sorted(HUB_DIR.glob("data/embeddings/*/embeddings.npz"))
    }


def available_embeddings() -> list[str]:
    """The names `load_embedding` accepts with the files downloaded so far."""
    gagneur = [name for name, file in GAGNEUR_FILES.items() if (GAGNEUR_DIR / file).exists()]
    return gagneur + list(hub_sets())


def read_gagneur(path: Path) -> pd.DataFrame:
    """Ensembl id -> vector, from a gzipped TSV with a `gene_id` column."""
    return pd.read_csv(path, sep="\t", index_col="gene_id")


def read_hub(directory: Path) -> pd.DataFrame:
    """Ensembl id -> vector, from `embeddings.npz` and the row labels in `genes.tsv`."""
    with np.load(directory / "embeddings.npz") as archive:
        matrix = archive["embeddings"]
    genes = pd.read_csv(directory / "genes.tsv", sep="\t").ensembl_gene_id
    return pd.DataFrame(matrix, index=genes)


def by_symbol(vectors: pd.DataFrame) -> pd.DataFrame:
    """Re-key from Ensembl ids to symbols.

    Ids without an HGNC gene are dropped; several ids of one gene are averaged.
    """
    symbols = vectors.index.map(GeneIds.from_ensembl())
    named = vectors[symbols.notna()].astype(np.float32)
    named = named.groupby(symbols[symbols.notna()]).mean()
    named.index.name = "gene"
    named.columns = range(named.shape[1])
    return named


def load_embedding(name: str) -> pd.DataFrame:
    """Gene symbol -> vector (float32). `name` is one of `available_embeddings()`."""
    if name in GAGNEUR_FILES and (path := GAGNEUR_DIR / GAGNEUR_FILES[name]).exists():
        return by_symbol(read_gagneur(path))
    if name in (hub := hub_sets()):
        return by_symbol(read_hub(hub[name]))
    raise KeyError(
        f"embedding {name!r} is not downloaded; have {available_embeddings()} "
        "(see `scripts/prepare_data.py --help`)"
    )


def shared_genes(names: list[str]) -> list[str]:
    """The genes that every embedding in `names` covers, sorted."""
    return sorted(set.intersection(*(set(load_embedding(name).index) for name in names)))

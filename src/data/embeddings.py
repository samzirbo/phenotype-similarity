"""Gene embeddings keyed by gene symbol: one row per gene, one column per dimension.

A minimal stand-in for the loaders of #7 (`src/embeddings.py` there), with the same call, so the
models can be built before that lands:

    from src.data.embeddings import load_embedding
    omics = load_embedding("omics")   # 19,021 genes x 256, omics.loc["BRCA1"] is a vector
"""

from functools import cache
from pathlib import Path

import numpy as np
import pandas as pd

from src.constants import GAGNEUR_DIR, GAGNEUR_FILES, HGNC_PATH


def read_ensembl_to_symbol(path: Path = HGNC_PATH) -> pd.Series:
    """Ensembl gene id -> approved HGNC symbol."""
    hgnc = pd.read_csv(path, sep="\t", dtype=str, usecols=["symbol", "status", "ensembl_gene_id"])
    hgnc = hgnc[hgnc.status == "Approved"].dropna(subset="ensembl_gene_id")
    return hgnc.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id").symbol


def by_symbol(vectors: pd.DataFrame, ensembl_to_symbol: pd.Series) -> pd.DataFrame:
    """Re-key an Ensembl-indexed table by symbol: unmapped ids dropped, duplicates averaged."""
    symbols = vectors.index.map(ensembl_to_symbol)
    named = vectors[symbols.notna()].astype(np.float32)
    named = named.groupby(symbols[symbols.notna()].rename("gene")).mean()
    named.columns = range(named.shape[1])
    return named


@cache
def load_embedding(name: str = "omics") -> pd.DataFrame:
    """Gene symbol -> vector (float32), genes x dimensions. `name` is a key of `GAGNEUR_FILES`."""
    path = GAGNEUR_DIR / GAGNEUR_FILES[name]
    for needed in (path, HGNC_PATH):
        if not needed.exists():
            raise FileNotFoundError(
                f"{needed} is missing: run `uv run python scripts/prepare_data.py embeddings`"
            )
    vectors = pd.read_csv(path, sep="\t", index_col="gene_id")
    return by_symbol(vectors, read_ensembl_to_symbol())

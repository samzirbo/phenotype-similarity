"""The shared gene IDs: Ensembl <-> HGNC <-> symbol.

Everything in the project (embeddings, HPO annotations, patients) is keyed by the current
HGNC-approved symbol.
"""

from functools import cache

import pandas as pd

from src.constants import GENE_IDS_PATH
from src.data.hgnc import COLUMNS


class GeneIds:
    """Static access to the gene ID table; the file is read once, on first use."""

    @staticmethod
    @cache
    def table() -> pd.DataFrame:
        """Gene identifiers and symbols, with `gene_idx` stored as an integer."""
        if not GENE_IDS_PATH.exists():
            raise FileNotFoundError(
                f"{GENE_IDS_PATH} is missing: run `uv run python scripts/prepare_data.py hgnc`"
            )
        dtypes = dict.fromkeys(COLUMNS, str) | {"gene_idx": "int64"}
        return pd.read_csv(GENE_IDS_PATH, sep="\t", dtype=dtypes)

    @staticmethod
    @cache
    def from_ensembl() -> pd.Series:
        """Ensembl gene id -> symbol."""
        table = GeneIds.table().dropna(subset="ensembl_gene_id")
        return table.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id").symbol

    @staticmethod
    @cache
    def renamed() -> dict[str, str]:
        """Former symbol -> current symbol, only where that is unambiguous.

        A former symbol that is now another gene's approved symbol, or that belonged to several
        genes, is left out.
        """
        table = GeneIds.table()
        former = table.assign(old=table.prev_symbol.str.split("|")).explode("old")
        former = former.dropna(subset="old")
        former = former[~former.old.isin(table.symbol)].drop_duplicates("old", keep=False)
        return dict(zip(former.old, former.symbol))

    @staticmethod
    def current(symbol: str) -> str:
        """The current symbol of a gene; unknown symbols are returned unchanged."""
        return GeneIds.renamed().get(symbol, symbol)

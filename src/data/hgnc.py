"""Shape the HGNC complete set into the shared gene ID table."""

from pathlib import Path

import pandas as pd

COLUMNS = ["symbol", "hgnc_id", "ensembl_gene_id", "entrez_id", "prev_symbol"]


def read_hgnc(path: Path) -> pd.DataFrame:
    """One row per approved HGNC gene; `prev_symbol` holds its former symbols, joined by `|`."""
    hgnc = pd.read_csv(path, sep="\t", dtype=str)
    hgnc = hgnc[hgnc.status == "Approved"]
    return hgnc[COLUMNS].sort_values("symbol", ignore_index=True)

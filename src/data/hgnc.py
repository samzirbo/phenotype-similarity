"""Shape the HGNC complete set into the shared gene ID table."""

from pathlib import Path

import pandas as pd

COLUMNS = ["symbol", "hgnc_id", "ensembl_gene_id", "entrez_id", "prev_symbol", "alias_symbol"]


def read_hgnc(path: Path) -> pd.DataFrame:
    """One row per approved HGNC gene with a zero-based index in symbol order."""
    hgnc = pd.read_csv(path, sep="\t", dtype=str)
    genes = hgnc.loc[hgnc.status == "Approved", COLUMNS].sort_values("symbol", ignore_index=True)
    genes.insert(0, "gene_idx", genes.index)
    return genes

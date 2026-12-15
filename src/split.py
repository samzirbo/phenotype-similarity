"""The fixed split of the HPO-annotated genes into test and cross-validation folds.

Test genes stand in for genes without phenotype annotations: a model never sees their rows of the
target scores. Genes that cause the same disease have nearly the same phenotypes, so they are kept
on the same side (see `gene_groups`); a random split would leak the answer through them.
"""

from functools import cache

import networkx as nx
import numpy as np
import pandas as pd

from src.annotations import Annotations
from src.constants import (
    N_FOLDS,
    SPLIT_MAX_GENES_PER_DISEASE,
    SPLIT_PATH,
    SPLIT_SEED,
    TEST_FRACTION,
)


def gene_groups(genes: pd.Index, links: pd.DataFrame, max_genes: int) -> pd.Series:
    """Gene -> group, named after the group's alphabetically first gene.

    Genes connected through a disease end up in one group. Diseases with more than `max_genes`
    genes are not used for this, or nearly half of all genes would form a single group.
    """
    size = links.groupby("disease_id").gene_symbol.transform("size")
    graph = nx.Graph()
    graph.add_nodes_from(("gene", gene) for gene in genes)
    graph.add_edges_from(
        (("gene", gene), ("disease", disease))
        for gene, disease in links[size <= max_genes].itertuples(index=False)
    )
    groups = {}
    for component in nx.connected_components(graph):
        members = sorted(name for kind, name in component if kind == "gene")
        groups.update(dict.fromkeys(members, members[0]))
    return pd.Series(groups).sort_index().rename_axis("gene")


def assign(groups: pd.Series, seed: int, test_fraction: float, n_folds: int) -> pd.DataFrame:
    """Gene -> `group`, `split` (train or test) and `fold` (0 to n_folds - 1, empty for test genes).

    Whole groups are dealt to the test set and the folds, largest first, each time at random but
    in proportion to how many genes the part still needs. The result depends only on the seed and
    on the group sizes, not on the order the genes came in.
    """
    sizes = groups.value_counts().sort_index()
    rng = np.random.default_rng(seed)
    order = np.lexsort((rng.random(len(sizes)), -sizes.to_numpy()))
    wanted = np.array([test_fraction] + [(1 - test_fraction) / n_folds] * n_folds) * len(groups)
    filled = np.zeros(len(wanted))
    part = {}
    for i in order:
        room = np.maximum(wanted - filled, 0)
        room = room if room.any() else np.ones(len(room))
        part[sizes.index[i]] = chosen = rng.choice(len(room), p=room / room.sum())
        filled[chosen] += sizes.iloc[i]
    parts = groups.map(part)
    return pd.DataFrame(
        {
            "group": groups,
            "split": np.where(parts == 0, "test", "train"),
            "fold": (parts - 1).where(parts > 0).astype("Int64"),
        }
    )


def build_split() -> pd.DataFrame:
    """The split of the genes of the pinned HPO release, with the settings from `src.constants`."""
    genes = Annotations.genes().index
    groups = gene_groups(genes, Annotations.links(), SPLIT_MAX_GENES_PER_DISEASE)
    return assign(groups, SPLIT_SEED, TEST_FRACTION, N_FOLDS)


class Split:
    """Static access to the saved split; the file is read once, on first use."""

    @staticmethod
    @cache
    def table() -> pd.DataFrame:
        """Gene symbol -> `group`, `split` (train or test) and `fold`, for every annotated gene."""
        if not SPLIT_PATH.exists():
            raise FileNotFoundError(f"{SPLIT_PATH} is missing: pull it from git or ask the team")
        table = pd.read_csv(SPLIT_PATH, sep="\t", index_col="gene", dtype={"fold": "Int64"})
        genes = Annotations.genes().index
        if set(table.index) != set(genes):
            raise ValueError(
                f"{SPLIT_PATH.name} does not match the annotated genes "
                f"({len(set(genes) - set(table.index))} missing, "
                f"{len(set(table.index) - set(genes))} extra): was it made with another "
                "HPO release or gene ID table? Ask before rebuilding it, it must stay fixed."
            )
        return table

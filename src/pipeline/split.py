"""Step 2: split the genes into a test set and cross-validation folds; patients follow their gene.

A minimal stand-in for the fixed split of #8 (same idea, recomputed from a seed, not saved):

    genes that cause the same disease ── one group ── whole groups dealt to test / fold 0..K-1

    gene     group   split   fold
    FBN1     FBN1    train      3
    ...
    TTN      TTN     test    <NA>

Genes of one disease have nearly the same phenotypes, so a random split would leak the answer
from a training gene to its held-out twin. Diseases with more than `max_genes` genes are not used
for grouping, or a few large ones would chain most genes into one group.
"""

import networkx as nx
import numpy as np
import pandas as pd

from src.data.hpo import read_genes_to_disease


def gene_groups(genes: pd.Index, max_genes: int = 5) -> pd.Series:
    """Gene -> group (named after its alphabetically first gene)."""
    links = read_genes_to_disease()[["gene_symbol", "disease_id"]]
    links = links[links.gene_symbol.isin(genes)].drop_duplicates()
    small = links.groupby("disease_id").gene_symbol.transform("size") <= max_genes
    graph = nx.Graph()
    graph.add_nodes_from(genes)
    for _, disease_genes in links[small].groupby("disease_id").gene_symbol:
        nx.add_path(graph, disease_genes)
    groups = {}
    for component in nx.connected_components(graph):
        groups.update(dict.fromkeys(component, min(component)))
    return pd.Series(groups, name="group").rename_axis("gene").loc[sorted(genes)]


def make_split(
    genes: pd.Index, n_folds: int = 5, test_fraction: float = 0.2, seed: int = 0
) -> pd.DataFrame:
    """Gene -> `group`, `split` (train / test) and `fold` (0..n_folds-1, NA for test).

    Groups are shuffled, then dealt largest first, each to the part (test or a fold) that is
    furthest below its target size. Deterministic for a given seed and set of genes.
    """
    groups = gene_groups(genes)
    sizes = groups.value_counts()
    sizes = sizes.loc[np.random.default_rng(seed).permutation(sizes.index)]
    sizes = sizes.sort_values(ascending=False, kind="stable")
    targets = np.array([test_fraction] + [(1 - test_fraction) / n_folds] * n_folds) * len(genes)
    filled = np.zeros(len(targets))
    part = {}
    for group, size in sizes.items():
        part[group] = chosen = int(np.argmax(targets - filled))
        filled[chosen] += size
    parts = groups.map(part)
    return pd.DataFrame(
        {
            "group": groups,
            "split": np.where(parts == 0, "test", "train"),
            "fold": (parts - 1).where(parts > 0).astype("Int64"),
        }
    )

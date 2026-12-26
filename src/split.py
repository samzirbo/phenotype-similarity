"""The fixed split of the HPO-annotated genes into a test set and cross-validation folds.

Test genes stand in for genes without phenotype annotations: a model never sees their rows of the
target scores. `build_split` makes the split in four steps:

1. `gene_groups`: genes that share a disease (one with at most `SPLIT_MAX_GENES_PER_DISEASE`
   genes) form a group. They have nearly the same phenotypes, so a group is never cut, or the
   answer would leak from training into test through a sibling gene.
2. `group_counts`: each group's genes, causal genes, patients and HPO terms.
3. `deal`: groups, largest first, each go to the part (test or a fold) that is least full.
4. `even_out`: groups move between parts until every part holds its share of every count.

Only these counts are used, never the scores or the embeddings, so no part is made easier or
harder for a model on purpose. The result is saved once by `scripts/make_split.py` and read with
`Split.table()`.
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
from src.patients import Patients


def gene_groups(genes: pd.Index, links: pd.DataFrame, max_genes: int) -> pd.Series:
    """Gene -> group, named after the group's alphabetically first gene.

    Genes linked to the same disease are joined, and joins chain: A-B through one disease and
    B-C through another make one group. Diseases with more than `max_genes` genes are skipped,
    or 38% of all genes would form a single group.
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


def group_counts(groups: pd.Series, patients: pd.Series, terms: pd.Series) -> pd.DataFrame:
    """Group -> its genes, causal genes (with a patient), patients and HPO terms.

    `patients` (patients a gene causes) and `terms` (HPO terms in its profile) are per gene;
    genes missing from them count as 0.
    """
    patients = patients.reindex(groups.index, fill_value=0)
    return (
        pd.DataFrame(
            {
                "genes": 1,
                "causal": (patients > 0).astype(int),
                "patients": patients,
                "terms": terms.reindex(groups.index, fill_value=0),
            }
        )
        .groupby(groups)
        .sum()
    )


def deal(share: np.ndarray, sizes: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Part of each group: largest first, each to the part that is least full after taking it.

    `share` is groups x counts, each group's share of every count; `sizes` the target share of
    each part. A part's fill is what it holds divided by its target (1 is on target), and "least
    full" is the smallest sum over the counts of fill². Ties are broken at random.
    """
    part = np.zeros(len(share), dtype=int)
    held = np.zeros((len(sizes), share.shape[1]))
    for i in np.lexsort((rng.random(len(share)), -share.max(axis=1))):
        cost = (((held + share[i]) / sizes[:, None]) ** 2).sum(axis=1)
        part[i] = rng.choice(np.flatnonzero(np.isclose(cost, cost.min())))
        held[part[i]] += share[i]
    return part


def even_out(
    part: np.ndarray, share: np.ndarray, sizes: np.ndarray, rng: np.random.Generator
) -> np.ndarray:
    """Move groups between parts until no move brings the parts closer to their targets.

    A part's gap is the sum over the counts of (1 - fill)². For each group, in random order, the
    change in the total gap is computed for every other part, and the group moves to the one that
    lowers it most, if any. Stops after a pass with no move.
    """
    part = part.copy()
    held = np.zeros((len(sizes), share.shape[1]))
    np.add.at(held, part, share)

    def gap(held: np.ndarray, parts: slice | int = slice(None)) -> np.ndarray:
        return ((1 - held / sizes[parts, None]) ** 2).sum(axis=-1)

    moved = True
    while moved:
        moved = False
        for i in rng.permutation(len(share)):
            a = part[i]
            leave = gap(held[a] - share[i], a) - gap(held[a], a)
            change = leave + gap(held + share[i]) - gap(held)
            change[a] = 0
            b = int(np.argmin(change))
            if change[b] < -1e-6:
                held[a] -= share[i]
                held[b] += share[i]
                part[i] = b
                moved = True
    return part


def fold_counts(split: pd.DataFrame, patients: pd.Series) -> pd.DataFrame:
    """Per part (fold 0 to 4, test): genes, causal genes, patients and the biggest gene's share."""
    n = patients.reindex(split.index, fill_value=0)
    part = split.fold.astype("string").fillna("test").rename("part")
    table = n.groupby(part).agg(
        genes="size", causal=lambda x: (x > 0).sum(), patients="sum", biggest="max"
    )
    top = n.groupby(part).idxmax()
    table["biggest"] = [f"{top[p]} {table.biggest[p] / table.patients[p]:.0%}" for p in table.index]
    return table


def build_split() -> pd.DataFrame:
    """Gene -> `group`, `split` (train or test) and `fold` (empty for test genes).

    Uses the pinned HPO release and patients, and the settings in `src.constants`.
    """
    genes = Annotations.genes().index
    groups = gene_groups(genes, Annotations.links(), SPLIT_MAX_GENES_PER_DISEASE)
    counts = group_counts(
        groups, Patients.table().gene.value_counts(), Annotations.gene_terms().map(len)
    )
    share = (counts / counts.sum()).to_numpy()
    sizes = np.array([TEST_FRACTION] + [(1 - TEST_FRACTION) / N_FOLDS] * N_FOLDS)  # test first
    rng = np.random.default_rng(SPLIT_SEED)
    part = even_out(deal(share, sizes, rng), share, sizes, rng)
    part = groups.map(pd.Series(part, index=counts.index))
    return pd.DataFrame(
        {
            "group": groups,
            "split": np.where(part == 0, "test", "train"),
            "fold": (part - 1).where(part > 0).astype("Int64"),
        }
    )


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

"""The HPO is-a hierarchy, restricted to the Phenotypic abnormality branch."""

from functools import cache

import networkx as nx

from src.constants import PHENOTYPIC_ABNORMALITY
from src.data.hpo import read_alternative_ids, read_ontology


class Ontology:
    """Static access to the pinned HPO release; `hp.json` is read once, on first use."""

    @staticmethod
    @cache
    def graph() -> nx.DiGraph:
        """The is-a graph (parent -> child), with each term's label as its `name` attribute."""
        names, edges = read_ontology()
        graph = nx.DiGraph(edges)
        nx.set_node_attributes(graph, names, "name")
        return graph

    @staticmethod
    @cache
    def terms() -> frozenset[str]:
        """Phenotypic abnormality and all its descendants."""
        root = PHENOTYPIC_ABNORMALITY
        return frozenset(nx.descendants(Ontology.graph(), root) | {root})

    @staticmethod
    @cache
    def alternative_ids() -> dict[str, str]:
        """Obsolete term -> the current term it was merged into."""
        return read_alternative_ids()

    @staticmethod
    def current(term: str) -> str:
        """The term itself, or the term it was merged into if it is obsolete."""
        return Ontology.alternative_ids().get(term, term)

    @staticmethod
    def name(term: str) -> str:
        return Ontology.graph().nodes[term]["name"]

    @staticmethod
    @cache
    def ancestors(term: str) -> frozenset[str]:
        """The term and all its ancestors within the branch."""
        return frozenset(nx.ancestors(Ontology.graph(), term) | {term}) & Ontology.terms()

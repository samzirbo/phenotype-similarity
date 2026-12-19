"""Patient embeddings: which branches of the HPO a patient's terms fall under.

    Z = phenotype_profile(data.patients)   # patients x 1,048 branches (depth 3), 0 or 1

Column `a` is 1 when one of the patient's terms is `a` or lies below it. The columns are the
HPO terms at most `depth` steps below *Phenotypic abnormality*: depth 1 gives the 23 organ
systems (*Abnormality of the nervous system*, ...), depth 3 (default) 1,048 branches.
"""

import networkx as nx
import numpy as np
import pandas as pd

from src.constants import PHENOTYPIC_ABNORMALITY
from src.ontology import Ontology


def branches(depth: int) -> list[str]:
    """The HPO terms 1 to `depth` steps below Phenotypic abnormality, sorted."""
    near = nx.single_source_shortest_path_length(Ontology.graph(), PHENOTYPIC_ABNORMALITY, depth)
    return sorted(term for term, steps in near.items() if steps > 0)


def phenotype_profile(patients: pd.DataFrame, depth: int = 3) -> np.ndarray:
    """Patients x branches: 1 where a patient's `observed` terms reach that branch."""
    columns = {term: i for i, term in enumerate(branches(depth))}
    Z = np.zeros((len(patients), len(columns)), dtype=np.float32)
    for row, terms in enumerate(patients.observed):
        hits = {columns[a] for t in terms for a in Ontology.ancestors(t) if a in columns}
        Z[row, list(hits)] = 1
    return Z

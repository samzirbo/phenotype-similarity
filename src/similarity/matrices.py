"""The matrices behind `Resnik.scores`: every query term set against every target at once.

sim(Q -> D) = (1 / |Q|) * sum over q in Q of best[q, D], and q's best match in D only needs the
union of D's ancestors (see notebooks/03-similarity-scores.ipynb, section 1):

    best[q, D] = max IC(a) over a in anc(q) & anc(D),   anc(D) = union of anc(d) over d in D

Sizes with the pinned releases (HPO 2026-09-01, phenopacket-store 0.1.27); they change with them:

    patients        10,305   query term sets (`Patients.table().observed`)
    patient terms    4,317   distinct terms the patients have
    HPO terms       19,178   every Phenotypic abnormality term, so that any ancestor has a row
    genes            5,268   target term sets (`Annotations.genes()`)

    step  matrix       rows x columns           real shape       entry                    stored
    1     members      patient x patient term   10,305 x 4,317   1 if the patient has q   sparse
    2     ancestor_ic  HPO term x gene          19,178 x 5,268   IC(a) if D has a         sparse
    3     best         patient term x gene       4,317 x 5,268   best[q, D]               dense
    4     total        patient x gene           10,305 x 5,268   sum of best over Q       dense
          sim          patient x gene           10,305 x 5,268   total / |Q|              dense

The examples below use the notebook's patient (atrial septal defect, short stature) and its three
diseases in place of genes: D1 has the same terms, D2 related ones, D3 unrelated ones.
"""

import numpy as np
import pandas as pd
from scipy import sparse

from src.ontology import Ontology
from src.similarity.information_content import IC


def members(term_sets: pd.Series, terms: pd.Index) -> sparse.csr_array:
    """Step 1, one-hot encoding: set x term, 1 where the set has the term, in `terms` order.

    For the patients: patient x patient term, 10,305 x 4,317, sparse (90,831 ones).

                 Atrial septal defect   Short stature   (every other term)
        Patient                     1               1                    0
    """
    rows = np.repeat(np.arange(len(term_sets)), term_sets.map(len))
    cols = terms.get_indexer([term for term_set in term_sets for term in term_set])
    shape = (len(term_sets), len(terms))
    return sparse.csr_array((np.ones(len(cols), np.float32), (rows, cols)), shape=shape)


def ancestor_ic(targets: pd.Series) -> sparse.csr_array:
    """Step 2: HPO term x target, IC(a) where the target has ancestor a, 0 elsewhere.

    Each target's terms are pooled into the union of their ancestors, one-hot encoded with
    `members` (target x HPO term), transposed, and every 1 is replaced by the IC of its row's
    term. Rows follow `IC.table()`. For the genes: 19,178 x 5,268, sparse (879,463 non-zeros).

                                       D1     D2     D3
        Phenotypic abnormality       0.00   0.00   0.00
        Abnormal heart morphology    1.69   1.69      0
        Abnormal cardiac septum      2.44   2.44      0
        Atrial septal defect         3.05      0      0
        Tall stature                    0   3.99      0
        ...                                              (19,178 rows)
    """
    ic = IC.table()
    ancestors = targets.map(lambda terms: frozenset().union(*map(Ontology.ancestors, terms)))
    return members(ancestors, ic.index).T.multiply(ic.to_numpy()[:, None]).tocsr()


def best_matches(query_terms: pd.Index, targets: pd.Series) -> np.ndarray:
    """Step 3: query term x target, best[q, D] = the IC of q's MICA with any term of D.

    The intersection anc(q) & anc(D) happens by indexing: the rows of q's ancestors in
    `ancestor_ic` keep the IC where D also has that ancestor and 0 elsewhere, so the maximum of
    each column is q's best match. For the patients' terms: 4,317 x 5,268, dense.

                                 D1     D2     D3
        Atrial septal defect   3.05   2.44   0.00
        Short stature          1.75   1.66   0.00
    """
    table = ancestor_ic(targets)
    rows = IC.table().index
    best = [
        table[rows.get_indexer(list(Ontology.ancestors(q)))].max(axis=0).toarray()
        for q in query_terms
    ]
    return np.vstack(best)


def one_sided(queries: pd.Series, targets: pd.Series) -> np.ndarray:
    """Step 4: query x target, sim(Q -> D) for every pair.

    total = members @ best (patient x patient term @ patient term x gene) sums each query's best
    matches, because `members` is 1 only on the query's own terms; dividing by |Q| last makes it
    the average. For the patients and genes: 10,305 x 5,268, dense.

                   D1     D2     D3
        total    4.80   4.10   0.00
        sim      2.40   2.05   0.00     (total / 2 terms)
    """
    query_terms = pd.Index(sorted(frozenset().union(*queries)))
    best = best_matches(query_terms, targets)
    total = members(queries, query_terms) @ best
    return total / queries.map(len).to_numpy()[:, None]

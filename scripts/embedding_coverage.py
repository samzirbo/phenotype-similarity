"""Which annotated and causal genes each embedding covers: `uv run python scripts/embedding_coverage.py`.

Writes `results/embedding_coverage.tsv` (one row per embedding) and
`results/embedding_missing_genes.tsv` (one row per embedding and missing gene).
"""

import pandas as pd

from src.annotations import Annotations
from src.constants import ROOT
from src.embeddings import available_embeddings, load_embedding
from src.patients import Patients
from src.utils import console

RESULTS_DIR = ROOT / "results"


def main() -> None:
    names = available_embeddings()
    if not names:
        raise SystemExit(
            "No embeddings downloaded: run `uv run python scripts/prepare_data.py gagneur`"
        )

    annotated = set(Annotations.genes().index)
    patients = Patients.table().gene.value_counts()
    causal = set(patients.index)
    summary, missing = [], []
    for name in names:
        embedding = load_embedding(name)
        genes = set(embedding.index)
        summary.append(
            {
                "embedding": name,
                "genes": len(genes),
                "dim": embedding.shape[1],
                "annotated_covered": len(annotated & genes),
                "annotated_missing": len(annotated - genes),
                "causal_covered": len(causal & genes),
                "causal_missing": len(causal - genes),
                "patients_covered": int(patients[patients.index.isin(genes)].sum()),
            }
        )
        missing += [
            {
                "embedding": name,
                "gene": gene,
                "hpo_annotated": gene in annotated,
                "patients": int(patients.get(gene, 0)),
            }
            for gene in sorted((annotated | causal) - genes)
        ]

    RESULTS_DIR.mkdir(exist_ok=True)
    summary = pd.DataFrame(summary)
    summary.to_csv(RESULTS_DIR / "embedding_coverage.tsv", sep="\t", index=False)
    columns = ["embedding", "gene", "hpo_annotated", "patients"]
    pd.DataFrame(missing, columns=columns).to_csv(
        RESULTS_DIR / "embedding_missing_genes.tsv", sep="\t", index=False
    )
    console.print(
        f"{len(annotated):,} HPO-annotated genes, {len(causal):,} causal genes, "
        f"{patients.sum():,} patients\n"
    )
    console.print(summary.to_string(index=False))


if __name__ == "__main__":
    main()

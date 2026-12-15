"""Write the fixed gene split once: `uv run python scripts/make_split.py`.

The saved file is committed and must not change, so this refuses to overwrite it.
"""

from typing import Annotated

import typer

from src.annotations import Annotations
from src.constants import N_FOLDS, SPLIT_PATH, TEST_FRACTION
from src.patients import Patients
from src.split import build_split
from src.utils import console

app = typer.Typer(add_completion=False)


@app.command()
def main(
    force: Annotated[
        bool, typer.Option("--force", help="Overwrite the saved split (changes it for everyone).")
    ] = False,
) -> None:
    """Split the annotated genes into a test set and cross-validation folds, and save it."""
    if SPLIT_PATH.exists() and not force:
        console.print(
            f"[red]{SPLIT_PATH} exists.[/] The split is fixed; use --force to replace it."
        )
        raise typer.Exit(1)
    split = build_split()
    SPLIT_PATH.parent.mkdir(parents=True, exist_ok=True)
    split.to_csv(SPLIT_PATH, sep="\t")

    parts = split.split.value_counts()
    console.print(f"saved {SPLIT_PATH}: {len(split):,} genes in {split.group.nunique():,} groups")
    console.print(
        f"  test {parts['test']:,} (target {TEST_FRACTION:.0%}), train {parts['train']:,}"
    )
    folds = split.fold.value_counts().sort_index()
    console.print(f"  {N_FOLDS} folds of {folds.min()} to {folds.max()} genes")
    console.print(f"  largest group {split.group.value_counts().max()} genes")

    links = Annotations.links()
    side = links.gene_symbol.map(split.split)
    shared = links.assign(side=side).groupby("disease_id").side.nunique() > 1
    test_genes = set(split.index[split.split == "test"])
    leaking = set(links[links.disease_id.isin(shared.index[shared])].gene_symbol) & test_genes
    console.print(f"  test genes sharing a disease with a training gene: {len(leaking):,}")

    patients = Patients.table()
    extra = ~patients.gene.isin(split.index)
    console.print(
        f"  {extra.sum()} patients ({patients.gene[extra].nunique()} genes) have a causal gene "
        "without HPO terms: they are the extra test set"
    )


if __name__ == "__main__":
    app()

"""Read the HPO release files and shape them into term graphs and phenotype profiles."""

import json
from itertools import takewhile
from pathlib import Path

import pandas as pd

from src.constants import HPO_DIR


def curie(uri: str) -> str:
    """`http://purl.obolibrary.org/obo/HP_0001631` -> `HP:0001631`."""
    return uri.rsplit("/", 1)[-1].replace("_", ":")


def read_ontology(path: Path = HPO_DIR / "hp.json") -> tuple[dict[str, str], list[tuple[str, str]]]:
    """Term names and is-a edges (parent, child) from `hp.json`."""
    graph = json.loads(Path(path).read_text())["graphs"][0]
    names = {curie(n["id"]): n.get("lbl") for n in graph["nodes"] if "/HP_" in n["id"]}
    edges = [(curie(e["obj"]), curie(e["sub"])) for e in graph["edges"] if e["pred"] == "is_a"]
    return names, edges


def read_alternative_ids(path: Path = HPO_DIR / "hp.json") -> dict[str, str]:
    """Obsolete term -> the current term it was merged into (its `hasAlternativeId` in `hp.json`)."""
    graph = json.loads(Path(path).read_text())["graphs"][0]
    return {
        prop["val"]: curie(node["id"])
        for node in graph["nodes"]
        for prop in node.get("meta", {}).get("basicPropertyValues", [])
        if prop["pred"].endswith("hasAlternativeId")
    }


def read_hpoa(path: Path = HPO_DIR / "phenotype.hpoa") -> pd.DataFrame:
    """Disease -> term rows of `phenotype.hpoa`: phenotypic abnormalities only, negated rows dropped."""
    with open(path) as f:
        n_header = sum(1 for _ in takewhile(lambda line: line.startswith("#"), f))
    hpoa = pd.read_csv(path, sep="\t", skiprows=n_header, dtype=str)
    return hpoa[(hpoa.aspect == "P") & (hpoa.qualifier != "NOT")].reset_index(drop=True)


def read_genes_to_disease(path: Path = HPO_DIR / "genes_to_disease.txt") -> pd.DataFrame:
    """Gene -> disease links from `genes_to_disease.txt`, without the few loci that have no symbol (`-`)."""
    return pd.read_csv(path, sep="\t", dtype=str, na_values="-").dropna(subset="gene_symbol")


def read_genes_to_phenotype(path: Path = HPO_DIR / "genes_to_phenotype.txt") -> pd.DataFrame:
    """Gene -> term rows of `genes_to_phenotype.txt`, as released.

    The file is `phenotype.hpoa` joined to `genes_to_disease.txt` without filtering: it keeps the
    negated (NOT) rows and a pseudo-gene `-` for loci without a symbol. We use it as is, like the
    mentors' scores.
    """
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def disease_profiles(hpoa: pd.DataFrame) -> pd.Series:
    """Disease id -> its set of HPO terms."""
    return hpoa.groupby("database_id").hpo_id.agg(frozenset)


def gene_profiles(genes_to_phenotype: pd.DataFrame) -> pd.Series:
    """Gene symbol -> its set of HPO terms."""
    return genes_to_phenotype.groupby("gene_symbol").hpo_id.agg(frozenset)

"""Constants shared by notebooks and scripts: data locations and pinned data versions."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RAW_DIR = DATA_DIR / "raw"

# Human Phenotype Ontology (HPO): the ontology and its annotations, all from one release.
# Releases: https://github.com/obophenotype/human-phenotype-ontology/releases
HPO_VERSION = "2026-09-01"
HPO_RELEASE_URL = (
    f"https://github.com/obophenotype/human-phenotype-ontology/releases/download/v{HPO_VERSION}"
)
HPO_DIR = RAW_DIR / "hpo"
HPO_FILES = (
    "hp.json",  # the ontology: terms and their is-a hierarchy
    "phenotype.hpoa",  # disease -> phenotype annotations
    "genes_to_phenotype.txt",  # gene -> phenotype annotations (through the gene's diseases)
    "genes_to_disease.txt",  # gene -> disease associations
)

# Root of the HPO branch used to describe patients, diseases and genes.
PHENOTYPIC_ABNORMALITY = "HP:0000118"

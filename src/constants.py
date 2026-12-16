"""Constants shared by notebooks and scripts: data locations and pinned data versions."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
PROCESSED_DIR = DATA_DIR / "processed"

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
    "genes_to_disease.txt",  # gene -> disease associations
)

# Phenopacket store (Danis et al. 2025): one GA4GH phenopacket per published patient.
# Releases: https://github.com/monarch-initiative/phenopacket-store/releases
PHENOPACKETS_VERSION = "0.1.27"
PHENOPACKETS_RELEASE_URL = f"https://github.com/monarch-initiative/phenopacket-store/releases/download/{PHENOPACKETS_VERSION}"
PHENOPACKETS_DIR = RAW_DIR / "phenopackets"

# Root of the HPO branch used to describe patients, diseases and genes.
PHENOTYPIC_ABNORMALITY = "HP:0000118"

# Target similarity scores (genes x patients), built by `scripts/prepare_data.py scores`.
SCORES_PATH = PROCESSED_DIR / "scores.npz"

# HGNC complete set, to map the Ensembl ids of the embeddings to gene symbols.
HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
HGNC_PATH = RAW_DIR / "hgnc" / "hgnc_complete_set.txt"

# Gagneur lab omics gene embedding (Brechtmann et al. 2023), as published with FuncRVP (MIT).
# A minimal stand-in for the embedding loaders of #7, with the same names.
FUNCRVP_COMMIT = "52df4885f96309c6610acfdf1e36f274a33eced6"
GAGNEUR_URL = (
    "https://raw.githubusercontent.com/gagneurlab/funcRVP/"
    f"{FUNCRVP_COMMIT}/scripts/utils/gene_embeddings"
)
GAGNEUR_DIR = RAW_DIR / "embeddings" / "gagneur"
GAGNEUR_FILES = {"omics": "omics_d256.tsv.gz"}

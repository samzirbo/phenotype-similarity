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
    "genes_to_phenotype.txt",  # gene -> phenotype annotations: the gene profiles and their IC
)

# Phenopacket store (Danis et al. 2025): one GA4GH phenopacket per published patient.
# Releases: https://github.com/monarch-initiative/phenopacket-store/releases
PHENOPACKETS_VERSION = "0.1.27"
PHENOPACKETS_RELEASE_URL = f"https://github.com/monarch-initiative/phenopacket-store/releases/download/{PHENOPACKETS_VERSION}"
PHENOPACKETS_DIR = RAW_DIR / "phenopackets"

# HGNC complete set: the source of the shared gene ID table. The built table is committed, so
# everyone maps IDs the same way; `scripts/prepare_data.py hgnc --force` rebuilds it
HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
HGNC_DIR = RAW_DIR / "hgnc"
GENE_IDS_PATH = PROCESSED_DIR / "gene_ids.tsv"

EMBEDDINGS_DIR = RAW_DIR / "embeddings"

# Target similarity scores (patients x genes), built by the scoring code and read by `Dataset`.
SCORES_PATH = PROCESSED_DIR / "scores.npz"

# The mentors' precomputed scores (shared on Slack, not downloadable): long format, one row per
# patient and gene. Only used to check that ours match (notebooks/03-similarity-scores.ipynb, §5).
MENTOR_SCORES_PATH = RAW_DIR / "mentors" / "phenopackets_hpo_sim_v2026-09-01.parquet"

# The fixed gene split, committed so that everyone trains and tests on the same genes.
# `scripts/make_split.py` writes it once; changing any value below does not change the saved file.
SPLIT_PATH = PROCESSED_DIR / "split.tsv"
SPLIT_SEED = 0
TEST_FRACTION = 0.2  # of the genes, held out as the test set
N_FOLDS = 5  # the remaining genes are cut into this many cross-validation folds
# Genes that share a disease go to the same side, except for diseases with more genes than this:
# those link too many genes (one cluster would hold 38% of them) so they are ignored.
SPLIT_MAX_GENES_PER_DISEASE = 5

# Gagneur lab embeddings (Brechtmann et al. 2023), as published with FuncRVP (MIT licence).
FUNCRVP_COMMIT = "52df4885f96309c6610acfdf1e36f274a33eced6"
GAGNEUR_URL = (
    "https://raw.githubusercontent.com/gagneurlab/funcRVP/"
    f"{FUNCRVP_COMMIT}/scripts/utils/gene_embeddings"
)
GAGNEUR_DIR = EMBEDDINGS_DIR / "gagneur"
GAGNEUR_FILES = {
    "omics": "omics_d256.tsv.gz",
    "pops": "pops_d256.tsv.gz",
    "omics_pops": "omics_pops_d512.tsv.gz",
}

# Gene Embedding Hub (Tabares et al. 2026). Each set has its own licence, see its README.md.
HUB_REPO = "BoevaLab/Gene-Embedding-Hub-dataset"
HUB_REVISION = "be4ceda18f562560c3f2253f054e2c3e5b97d31f"
HUB_DIR = EMBEDDINGS_DIR / "hub"

# Root of the HPO branch used to describe patients, diseases and genes.
PHENOTYPIC_ABNORMALITY = "HP:0000118"

# Target similarity scores (genes x patients), built by `scripts/prepare_data.py scores`.
SCORES_PATH = PROCESSED_DIR / "scores.npz"

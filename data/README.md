# data/

Data lives here and is committed to the repo, so everyone (and Colab) gets it with a clone. Raw downloads go in `data/raw/`, anything derived from them in `data/processed/`. Note each source below.

GitHub refuses files over 100 MB and warns above 50 MB. Files that big go in the shared Google Drive folder `MyDrive/phenotype-similarity/data` instead (on Colab: *Files* sidebar → *Mount Drive*), and get a row here saying so.

| Dataset | Source | Local path | Notes |
|---|---|---|---|
| Phenopackets (patient HPO terms + causal genes) | Danis et al. 2025, [phenopacket-store release](https://github.com/monarch-initiative/phenopacket-store/releases), version pinned in `src/constants.py` | `data/raw/phenopackets/` | Not committed (~20 MB zip): `uv run python scripts/prepare_data.py phenopackets` |
| Gene ID table (Ensembl ↔ HGNC ↔ symbol) | [HGNC complete set](https://www.genenames.org/download/), current release at build time | `data/processed/gene_ids.tsv` | Committed (built once): `uv run python scripts/prepare_data.py hgnc`, `--force` to rebuild |
| Gene embeddings (Gagneur lab): `omics` (d=256), `pops` (d=256), `omics_pops` (d=512) | Brechtmann et al. 2023, files from [gagneurlab/funcRVP](https://github.com/gagneurlab/funcRVP/tree/orga-configs/scripts/utils/gene_embeddings) (MIT), commit pinned in `src/constants.py` | `data/raw/embeddings/gagneur/` | Not committed (~130 MB): `uv run python scripts/prepare_data.py gagneur` |
| Gene Embedding Hub | Tabares et al. 2026, [dataset](https://huggingface.co/datasets/BoevaLab/Gene-Embedding-Hub-dataset), revision pinned in `src/constants.py`; licence differs per set | `data/raw/embeddings/hub/` | Not committed (~4 GB): `uv run python scripts/prepare_data.py hub` |
| Precomputed phenotype similarity scores | From the mentors | `data/raw/mentors/phenopackets_hpo_sim_v2026-09-01.parquet` | Used for verification in notebook 03, section 5 |
| Target scores: symmetric Resnik (same as the mentors' precomputed scores), gene × patient (5,268 × 10,305, float32) | computed by us from the HPO annotations and phenopackets (#6) | `data/processed/scores.npz` | Not committed (~140 MB): `uv run python scripts/prepare_data.py scores`, read with `src.data.scores.read_scores()` |
| Gene split: test genes and 5 cross-validation folds | `uv run python scripts/make_split.py`, settings in `src/constants.py` | `data/processed/split.tsv` | Committed and fixed: never rebuild it, the script refuses to overwrite it |
| Human Phenotype Ontology + annotations (`hp.json`, `phenotype.hpoa`, `genes_to_disease.txt`, `genes_to_phenotype.txt`) | [HPO release](https://github.com/obophenotype/human-phenotype-ontology/releases), version pinned in `src/constants.py` | `data/raw/hpo/` | Not committed (~60 MB): `uv run python scripts/prepare_data.py hpo` |

Run `uv run python scripts/prepare_data.py hpo scores` when switching from the old one-sided scores. This fetches the missing HPO table and replaces outdated targets. The symmetric score uses all 5,269 gene profiles for information content and excludes the `-` placeholder from ranking.

## Gene IDs and embeddings

Genes are keyed by their current HGNC-approved symbol everywhere: embeddings, `Annotations.genes()` and `Patients.table().gene`.

`gene_ids.tsv` stores one row per approved symbol with its HGNC, Ensembl and NCBI Gene IDs. `prev_symbol` and `alias_symbol` store former and alternative symbols, respectively, separated by `|` when there is more than one. `gene_idx` is a zero-based row index for matrices aligned to this table. Reindex a loaded embedding by the table's symbol order before using `gene_idx` as a matrix offset. Keep the table used to build any saved matrix, since rebuilding from a newer HGNC release can change indices.

```python
from src.embeddings import available_embeddings, load_embedding

omics = load_embedding("omics")  # genes x d DataFrame; omics.loc["BRCA1"] is one vector
```

`uv run python scripts/embedding_coverage.py` reports how many HPO-annotated and causal genes each downloaded embedding covers, and lists the missing ones in `results/embedding_missing_genes.tsv`.

`pops` and `omics_pops` include curated annotations (GO, KEGG, Reactome, Mouse Genome databases, protein interactions), so part of what they know may come from phenotype knowledge. `omics` is built from experimental data and protein sequence; compare against it before crediting a result to `pops`.

## Training and test data

One line gives a model everything, with the same genes in every run:

```python
from src.dataset import Dataset

data = Dataset.load("omics")  # or any name from available_embeddings()
data.train.X, data.train.Y  # embeddings (genes x d), true scores (genes x patients)
data.test.X, data.test.Y  # test genes: their score rows are never used for training
data = Dataset.load("omics", fold=0)  # also data.valid: fold 0, taken out of data.train
```

- **Split by gene.** The test genes (20%) stand in for genes without HPO terms. Genes that cause the same disease have nearly the same phenotypes, so they stay on the same side; diseases with more than 5 genes are ignored for this, or 38% of the genes would form one group. This lowers the share of test genes that share a disease with a training gene from about 47% (random split) to about 31%, it does not remove it. The training genes are cut into 5 folds the same way.
- **Extra test set.** 127 patients (10 genes) have a causal gene without HPO terms. They are `data.patients.split == "extra"`; `data.extra.X` holds the embeddings of those genes. They have no true scores, so a model is judged on how it ranks their gene from predictions alone. Leave them out of training.
- **Patients** are the columns of `Y`; `data.patients` says for each the causal gene and its split.
- **Genes without an embedding** are left out of every part and counted in `data.dropped`. To compare embeddings on the same genes: `Dataset.load(name, genes=shared_genes([...]))` (from `src.embeddings`).

# data/

Data lives here and is committed to the repo, so everyone (and Colab) gets it with a clone. Raw downloads go in `data/raw/`, anything derived from them in `data/processed/`. Note each source below.

GitHub refuses files over 100 MB and warns above 50 MB. Files that big go in the shared Google Drive folder `MyDrive/phenotype-similarity/data` instead (on Colab: *Files* sidebar → *Mount Drive*), and get a row here saying so.

| Dataset | Source | Local path | Notes |
|---|---|---|---|
| Phenopackets (patient HPO terms + causal genes) | Danis et al. 2025, [phenopacket-store release](https://github.com/monarch-initiative/phenopacket-store/releases), version pinned in `src/constants.py` | `data/raw/phenopackets/` | Not committed (~20 MB zip): `uv run python scripts/prepare_data.py phenopackets` |
| Gene embeddings (Gagneur lab): `omics` (19,021 genes × 256) | Brechtmann et al. 2023, as published with [FuncRVP](https://github.com/gagneurlab/funcRVP) (commit pinned in `src/constants.py`), Ensembl ids mapped to symbols with the [HGNC complete set](https://www.genenames.org/download/) | `data/raw/embeddings/gagneur/`, `data/raw/hgnc/` | Not committed (~40 MB): `uv run python scripts/prepare_data.py embeddings`, read with `src.data.embeddings.load_embedding("omics")` (stand-in until #7) |
| Gene Embedding Hub | <https://huggingface.co/spaces/BoevaLab/Gene-Embedding-Hub> | | |
| Precomputed phenotype similarity scores | from the mentors | | |
| Target scores: one-sided Resnik, gene × patient (5,268 × 10,305, float32) | computed by us from the HPO annotations and phenopackets (#6) | `data/processed/scores.npz` | Not committed (~140 MB): `uv run python scripts/prepare_data.py scores`, read with `src.data.scores.read_scores()` |
| Human Phenotype Ontology + annotations (`hp.json`, `phenotype.hpoa`, `genes_to_disease.txt`) | [HPO release](https://github.com/obophenotype/human-phenotype-ontology/releases), version pinned in `src/constants.py` | `data/raw/hpo/` | Not committed (~60 MB): `uv run python scripts/prepare_data.py hpo` |

# data/

Data lives here and is committed to the repo, so everyone (and Colab) gets it with a clone. Raw downloads go in `data/raw/`, anything derived from them in `data/processed/`. Note each source below.

GitHub refuses files over 100 MB and warns above 50 MB. Files that big go in the shared Google Drive folder `MyDrive/phenotype-similarity/data` instead (on Colab: *Files* sidebar → *Mount Drive*), and get a row here saying so.

| Dataset | Source | Local path | Notes |
|---|---|---|---|
| Phenopackets (patient HPO terms + causal genes) | Danis et al. 2025, [phenopacket-store release](https://github.com/monarch-initiative/phenopacket-store/releases), version pinned in `src/constants.py` | `data/raw/phenopackets/` | Not committed (~20 MB zip): `uv run python scripts/download.py phenopackets` |
| Gene embeddings (Gagneur lab) | Brechtmann et al. 2023 | | |
| Gene Embedding Hub | <https://huggingface.co/spaces/BoevaLab/Gene-Embedding-Hub> | | |
| Precomputed phenotype similarity scores | from the mentors | | |
| Human Phenotype Ontology + annotations (`hp.json`, `phenotype.hpoa`, `genes_to_disease.txt`) | [HPO release](https://github.com/obophenotype/human-phenotype-ontology/releases), version pinned in `src/constants.py` | `data/raw/hpo/` | Not committed (~60 MB): `uv run python scripts/download.py hpo` |

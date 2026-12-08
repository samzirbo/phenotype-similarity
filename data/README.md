# data/

Data lives here and is committed to the repo, so everyone (and Colab) gets it with a clone. Raw downloads go in `data/raw/`, anything derived from them in `data/processed/`. Note each source below.

GitHub refuses files over 100 MB and warns above 50 MB. Files that big go in the shared Google Drive folder `MyDrive/phenotype-similarity/data` instead (on Colab: `USE_DRIVE = True` in the setup notebook), and get a row here saying so.

| Dataset | Source | Local path | Notes |
|---|---|---|---|
| Phenopackets (patient HPO terms + causal genes) | Danis et al. 2025, see [docs/task.md](../docs/task.md) | | |
| Gene embeddings (Gagneur lab) | Brechtmann et al. 2023 | | |
| Gene Embedding Hub | <https://huggingface.co/spaces/BoevaLab/Gene-Embedding-Hub> | | |
| Precomputed phenotype similarity scores | from the mentors | | |

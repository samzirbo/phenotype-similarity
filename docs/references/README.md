# References

Papers listed in the [project description](../task.md). PDFs live in this folder; add new ones with the same naming scheme (`firstauthorYEAR_short-title.pdf`) and a row in the table below.

| File | Paper | Why it matters for us |
|---|---|---|
| [danis2025_phenopacket-corpus.pdf](danis2025_phenopacket-corpus.pdf) | Danis *et al.* A corpus of GA4GH phenopackets: case-level phenotyping for genomic diagnostics and discovery. *HGG Advances* 6, 100371 (2025). [doi:10.1016/j.xhgg.2024.100371](https://doi.org/10.1016/j.xhgg.2024.100371) | **Data:** patient HPO terms and causal genes |
| [brechtmann2023_functional-gene-embeddings.pdf](brechtmann2023_functional-gene-embeddings.pdf) | Brechtmann *et al.* Evaluation of input data modality choices on functional gene embeddings. *NAR Genom. Bioinform.* 5, lqad095 (2023). [doi:10.1093/nargab/lqad095](https://doi.org/10.1093/nargab/lqad095) | **Data:** precomputed gene embeddings (Gagneur lab) |
| [tabares2026_gene-embedding-hub.pdf](tabares2026_gene-embedding-hub.pdf) | Tabares, Bohl & Boeva. Gene Embedding Hub: a standardized resource for human gene representations. *bioRxiv* (2026). [doi:10.64898/2026.10.29.762818](https://doi.org/10.64898/2026.10.29.762818) · [Hugging Face space](https://huggingface.co/spaces/BoevaLab/Gene-Embedding-Hub) | **Data:** more precomputed gene embeddings |
| [kohler2009_semantic-similarity-ontologies.pdf](kohler2009_semantic-similarity-ontologies.pdf) | Köhler *et al.* Clinical diagnostics in human genetics with semantic similarity searches in ontologies. *AJHG* 85, 457–464 (2009). [doi:10.1016/j.ajhg.2009.09.003](https://doi.org/10.1016/j.ajhg.2009.09.003) | **Target:** how the precomputed phenotype similarity scores were made (Phenomizer) |
| [coleman2025_semantic-similarity-algorithms.pdf](coleman2025_semantic-similarity-algorithms.pdf) | Coleman, Danis, Reese & Robinson. Performance of information theory derived semantic similarity algorithms for differential diagnosis and clustering. *bioRxiv* (2025). [doi:10.1101/2025.11.17.688933](https://doi.org/10.1101/2025.11.17.688933) | **Metrics:** comparison of phenotype similarity measures |
| [smedley2015_exomiser.pdf](smedley2015_exomiser.pdf) | Smedley *et al.* Next-generation diagnostics and disease-gene discovery with the Exomiser. *Nat. Protoc.* 10, 2004–2015 (2015). [doi:10.1038/nprot.2015.124](https://doi.org/10.1038/nprot.2015.124) | **SOTA:** phenotype-driven gene prioritisation to compare against |
| [smedley2013_phenodigm.pdf](smedley2013_phenodigm.pdf) | Smedley *et al.* PhenoDigm: analyzing curated annotations to associate animal models with human diseases. *Database* 2013, bat025 (2013). [doi:10.1093/database/bat025](https://doi.org/10.1093/database/bat025) | **SOTA:** Exomiser's scores for genes without human phenotype annotations |
| [robinson2020_lirical.pdf](robinson2020_lirical.pdf) | Robinson *et al.* Interpretable clinical genomics with a likelihood ratio paradigm (LIRICAL). *AJHG* 107, 403–417 (2020). [PMID 32755546](https://pubmed.ncbi.nlm.nih.gov/32755546/) | **Baseline:** LIRICAL in phenotype-only mode |

Versions: all are the published articles except Exomiser (PMC author manuscript) and Coleman 2025 / Tabares 2026 (bioRxiv preprints). `scripts/fetch_references.py` (also runnable from the Actions tab) re-downloads what it can, but publishers often block automated downloads.

Other resources from the description: [Phenomiser](https://github.com/TheJacksonLaboratory/Phenomiser) · [Human Phenotype Ontology](https://hpo.jax.org/)

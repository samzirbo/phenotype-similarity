# P10: Improve phenotype similarity prediction with functional gene embeddings

> Project description for the TUM course *Machine Learning for Human Genetics* (ML4HuGen), converted from the course's Google Doc ("P10_phenotype_similarity_prediction") on 2026-12-08. The papers referenced below are stored in [`references/`](references/README.md).

### Mentors

Anna von Bachmann, Eva Holtkamp, Gagneur lab

### Motivation

In rare disease, patients are described by their clinical features, encoded as standardized phenotype terms from the Human Phenotype Ontology (HPO), such as “seizures” or “short stature”. Matching a patient’s phenotypes to the phenotypes known for each gene helps identify the disease-causing gene, assuming that patients show phenotypes that are similar to those associated to their causal gene. For understudied genes without known phenotype associations, phenotype similarity cannot be computed, which limits rare disease diagnostics. Functional data (e.g. gene expression, protein structure) exists for all genes and can be used to predict phenotype similarity for genes without phenotype annotations.

### Goal

1. Integrate different biological modalities into gene embeddings to predict patient-gene phenotype similarity
2. Benchmark different embeddings and model architectures on predicting phenotype similarity and ranking rare disease causing genes
3. Compare different phenotype similarity metrics

### Steps

1. **Set up a baseline:** Train a simple model (e.g. linear regression) that predicts patient-gene phenotype similarity from a gene embedding.
2. **Define the evaluation**
   1. *Prediction quality:* how well do predicted similarities match the true ones (e.g. correlation, error)?
   2. *Diagnostic value:* for each proband, where does the causal gene rank among all genes (e.g. mean rank, top-k)?
3. **Benchmark**
   1. *Embeddings and architectures:*
      - compare gene embeddings integrating different biological modalities, and test ways of combining them (e.g. concatenation, autoencoders, ...).
      - Test different model architectures for phenotype similarity prediction e.g. linear regression, simple NN
   2. *Similarity metrics:* compare different phenotype similarity metrics and test how the choice affects prediction and causal gene ranking.
   3. *Comparison to state-of-the-art methods:* evaluate how your predicted phenotype similarities perform compared to phenotype scores from state-of-the-art methods, such as Exomiser.
4. **Analyse and interpret**: Which modalities or metrics help most, and for which kinds of genes or patients?

### Data sources

* Published phenopackets: patient phenotypes (HPO terms) and causal genes
  * Danis, D. *et al.* A corpus of GA4GH phenopackets: Case-level phenotyping for genomic diagnostics and discovery. *Hum. Genet. Genom. Adv.* **6**, 100371 (2025).
    <https://www.sciencedirect.com/science/article/pii/S2666247724001118>
* Precomputed gene embeddings
  * Brechtmann, F., Bechtler, T., Londhe, S., Mertes, C. & Gagneur, J. Evaluation of input data modality choices on functional gene embeddings. *NAR Genom. Bioinform.* **5**, lqad095 (2023).
    <https://academic.oup.com/nargab/article/5/4/lqad095/7337624>
  * Tabares, D., Bohl, M. & Boeva, V. Gene Embedding Hub: a standardized resource for human gene representations. https://doi.org/10.64898/2026.10.29.762818 (2026) doi:10.64898/2026.10.29.762818.
    <https://www.biorxiv.org/content/10.64898/2026.10.29.762818v1>
    <https://huggingface.co/spaces/BoevaLab/Gene-Embedding-Hub>
* Precomputed phenotype similarity scores
  * scores were precomputed following this approach:
    Köhler, S. *et al.* Clinical Diagnostics in Human Genetics with Semantic Similarity Searches in Ontologies. *Am. J. Hum. Genet.* 85, 457–464 (2009).
    <http://sciencedirect.com/science/article/pii/S0002929709003991>

### Additional Literature/Resources

Please also check the papers listed under data sources!

* Comparison of different approaches for phenotype similarity calculation:
  Coleman, B., Danis, D., Reese, J. & Robinson, P. Performance of Information Theory Derived Semantic Similarity Algorithms for Differential Diagnosis and Clustering. *bioRxiv* 2025.11.17.688933 (2025) doi:10.1101/2025.11.17.688933.
  <https://www.biorxiv.org/content/10.1101/2025.11.17.688933v1>
* Phenotype similarity for rare disease diagnostics:
  Exomiser, phenotype-driven state-of-the-art method:
  Smedley, D. *et al.* Next-generation diagnostics and disease-gene discovery with the Exomiser. *Nat. Protoc.* **10**, 2004–2015 (2015).
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC5467691/>
* Phenotype scores used in Exomiser:
  * For genes with known human phenotype associations:
    Köhler, S. *et al.* Clinical Diagnostics in Human Genetics with Semantic Similarity Searches in Ontologies. *Am. J. Hum. Genet.* 85, 457–464 (2009).
    <http://sciencedirect.com/science/article/pii/S0002929709003991>
    <https://github.com/TheJacksonLaboratory/Phenomiser>
  * Extension to genes without known human phenotype annotation:
    Smedley, D. *et al.* PhenoDigm: analyzing curated annotations to associate animal models with human diseases. *Database* **2013**, bat025 (2013).
    <https://academic.oup.com/database/article/doi/10.1093/database/bat025/333089>

  LIRICAL in phenotype only mode could serve as baseline <https://pubmed.ncbi.nlm.nih.gov/32755546/>
* Human Phenotype Ontology
  <https://hpo.jax.org/>

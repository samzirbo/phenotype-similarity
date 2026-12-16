# results/

Metrics, plots and model outputs.

`uv run python scripts/run_experiment.py` writes one folder per run, named `<model>-<embedding>-alpha<α>` (`-test` for the final test-set run):

| File | Contents |
|---|---|
| `config.json` | everything that defines the run (model, parameters, embedding, folds, seed) |
| `folds.csv` | one row per fold and `scores` (`model` or `oracle`): every metric of `src/evaluation` |
| `summary.csv` | mean and std over the folds |
| `ranks.csv` | patient id → fold, rank of the causal gene by the model and by the oracle |

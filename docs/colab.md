# Running on Google Colab

Use Colab when you need a GPU or more memory than your laptop has. Day-to-day coding happens locally (see the README); Colab pulls the same code from GitHub.

## Every session

1. *File → Open notebook → GitHub*, search `samzirbo/phenotype-similarity`, and open [`notebooks/00-colab-setup.ipynb`](../notebooks/00-colab-setup.ipynb) (or your own notebook with its cells at the top).
2. For a GPU: *Runtime → Change runtime type → T4 GPU* (free tier, availability varies).
3. Run all cells. They:
   - clone the repo and move into it;
   - run `uv sync` (uv comes preinstalled on Colab), which builds the same environment as locally from `uv.lock`;
   - run `nvidia-smi` and check that PyTorch in that environment sees the GPU.
4. Run code with `uv run`, e.g. `!uv run python scripts/train.py`. Notebook cells themselves run on Colab's own Python, not the uv environment, so put real work in `scripts/` or `src/` and call it through `uv run`.

## Things to know

- **Colab's disk is wiped when the session ends.** Data committed to `data/` comes back with every clone. For anything else you want to keep (large files, checkpoints), open the *Files* sidebar and click *Mount Drive*; your Drive then appears under `/content/drive/MyDrive`.
- **Code changes**: make them locally and push; in a running Colab session, `!git pull` picks them up. Edits made in Colab are lost when the session ends.
- **Saving a notebook back to GitHub**: *File → Save a copy in GitHub*, pick the repo, branch and path (e.g. `notebooks/03-ab-train-mlp.ipynb`). This needs write access to the repo (see the README).
- **Python version**: `uv sync` uses Python 3.12 from `.python-version`, on Colab too (uv downloads it if needed).
- **Free-tier limits**: sessions disconnect after ~90 min idle or ~12 h total, and GPU access isn't guaranteed. Save checkpoints to Drive during long runs.

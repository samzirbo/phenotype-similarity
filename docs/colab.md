# Running on Google Colab

Use Colab when you need a GPU or more memory than your laptop has. Day-to-day coding happens locally (see the README); Colab pulls the same code from GitHub.

## Every session

1. *File → Open notebook → GitHub*, search `samzirbo/phenotype-similarity`, and open [`notebooks/00-colab-setup.ipynb`](../notebooks/00-colab-setup.ipynb) (or your own notebook with its cells at the top).
2. For a GPU: *Runtime → Change runtime type → T4 GPU* (free tier, availability varies).
3. Run all cells. They:
   - clone the repo and move into it;
   - install the project (`pip install -e .`), keeping Colab's own PyTorch;
   - run `nvidia-smi` to show the GPU.
4. Import shared code as usual: `from src... import ...`.

## Things to know

- **Colab's disk is wiped when the session ends.** Data committed to `data/` comes back with every clone. For anything else you want to keep (large files, checkpoints), open the *Files* sidebar and click *Mount Drive*; your Drive then appears under `/content/drive/MyDrive`.
- **Code changes**: make them locally and push; in a running Colab session, `!git pull` picks them up. Edits made in Colab are lost when the session ends.
- **Saving a notebook back to GitHub**: *File → Save a copy in GitHub*, pick the repo, branch and path (e.g. `notebooks/03-ab-train-mlp.ipynb`). This needs write access to the repo (see the README).
- **Python version**: locally we use 3.12; Colab currently runs 3.13. The project supports both.
- **Free-tier limits**: sessions disconnect after ~90 min idle or ~12 h total, and GPU access isn't guaranteed. Save checkpoints to Drive during long runs.

# Running on Google Colab

Use Colab when you need a GPU or more memory than your laptop has. Day-to-day coding happens locally (see the README); Colab pulls the same code from GitHub.

## One-time setup (each person)

Let Colab see the repo's notebooks: *File → Open notebook → GitHub*, tick *Include private repos*, and approve Colab in the GitHub window that opens.

## Every session

1. *File → Open notebook → GitHub*, pick `samzirbo/phenotype-similarity`, and open [`notebooks/00-colab-setup.ipynb`](../notebooks/00-colab-setup.ipynb) (or your own notebook with its cells at the top).
2. For a GPU: *Runtime → Change runtime type → T4 GPU* (free tier, availability varies).
3. Run all cells. They:
   - sign you in to GitHub: open the printed link, enter the one-time code and approve;
   - clone the repo and move into it;
   - install the project (`pip install -e .`), keeping Colab's own PyTorch;
   - run `nvidia-smi` to show the GPU.
4. Import shared code as usual: `from src... import ...`.

## Things to know

- **Colab's disk is wiped when the session ends.** Data committed to `data/` comes back with every clone. For anything else you want to keep (large files, checkpoints), open the *Files* sidebar and click *Mount Drive*; your Drive then appears under `/content/drive/MyDrive`.
- **Code changes**: make them locally and push, then re-run the setup cell in Colab to pull them. Edits made inside `/content/phenotype-similarity` are lost when the session ends unless you commit and push them from there.
- **Saving a notebook back to GitHub**: *File → Save a copy in GitHub*, pick the repo, branch and path (e.g. `notebooks/03-ab-train-mlp.ipynb`).
- **Python version**: locally we use 3.12; Colab currently runs 3.13. The project supports both, and the setup cell prints which one you got.
- **Free-tier limits**: sessions disconnect after ~90 min idle or ~12 h total, and GPU access isn't guaranteed. Save checkpoints to Drive during long runs.

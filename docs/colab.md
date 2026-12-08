# Running on Google Colab

Use Colab when you need a GPU or more memory than your laptop has. Day-to-day coding happens locally (see the README); Colab pulls the same code from GitHub.

## One-time setup (each person)

1. **Create a GitHub token** so Colab can clone this private repo:
   GitHub → *Settings → Developer settings → Personal access tokens → Fine-grained tokens → Generate new token*.
   - Repository access: *Only select repositories* → `samzirbo/phenotype-similarity`
   - Permissions: *Contents → Read-only* (choose *Read and write* only if you want to push from Colab)
   - Pick an expiry after the end of the project (e.g. March 2027).
2. **Store it in Colab**: open any notebook in Colab, click the key icon (*Secrets*) in the left sidebar, add a secret named `GITHUB_TOKEN` with the token as its value, and switch on *Notebook access*. Secrets stay in your Google account; never paste the token into a notebook cell.
3. **Let Colab see the repo's notebooks**: *File → Open notebook → GitHub*, tick *Include private repos*, and authorise Colab when GitHub asks.

## Every session

1. *File → Open notebook → GitHub*, pick `samzirbo/phenotype-similarity`, and open [`notebooks/00-colab-setup.ipynb`](../notebooks/00-colab-setup.ipynb) (or your own notebook with its cells at the top).
2. For a GPU: *Runtime → Change runtime type → T4 GPU* (free tier, availability varies).
3. Run the setup cells. They:
   - clone the repo into `/content/phenotype-similarity`, or `git pull` if it's already there;
   - install the project with `uv pip install --system -e .`, which keeps Colab's own PyTorch/CUDA and adds what's missing;
   - mount Google Drive and link `MyDrive/phenotype-similarity/data` to `data/drive/` in the repo;
   - run `nvidia-smi` to show the GPU, and print the Python/PyTorch versions.
4. Import shared code as usual: `from src... import ...`.

## Things to know

- **Colab's disk is wiped when the session ends.** Keep datasets, checkpoints and results you want to keep under `data/drive/` (that is, in your Drive). Share the Drive folder with the team if others need the same files.
- **Code changes**: make them locally and push, then re-run the setup cell in Colab to pull them. Edits made inside `/content/phenotype-similarity` are lost when the session ends unless you commit and push them (needs a token with write access).
- **Saving a notebook back to GitHub**: *File → Save a copy in GitHub*, pick the repo, branch and path (e.g. `notebooks/03-ab-train-mlp.ipynb`).
- **Python version**: the project targets 3.12. Colab's runtime is usually 3.12 too; the setup cell prints which one you got.
- **Free-tier limits**: sessions disconnect after ~90 min idle or ~12 h total, and GPU access isn't guaranteed. Save checkpoints to Drive during long runs.

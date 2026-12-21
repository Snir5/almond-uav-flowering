# Publishing this folder as a GitHub repository

Status: published on 2026-12-21 at https://github.com/Snir5/almond-uav-flowering (Release v1.0.0 holds the weights;
the repository URL is filled in). The steps below are kept as a record and for a re-publication elsewhere.

The folder is ready to be a repository on its own. It is not a git repository yet. Replace `<GITHUB_USER>` and
`<REPO_NAME>` below (for example `almond-uav-flowering`).

## 1. Copy the folder out of the thesis repository

```bash
cp -R ~/Thesis/COMPAG_paper_repo_2026-12-21 ~/<REPO_NAME>
cd ~/<REPO_NAME>
find . -name .DS_Store -delete; find . -name __pycache__ -type d -prune -exec rm -rf {} +
```

## 2. Create the repository and push

```bash
git init -b main
git add .
git status            # models/best_model.pth must NOT be listed (it is in .gitignore)
git commit -m "Initial release: code and derived data for the COMPAG manuscript"
gh repo create <GITHUB_USER>/<REPO_NAME> --public --source . --push --description "UAV individual-tree segmentation and multiseason bloom phenotyping in almond orchards (code and data)"
```

Without the GitHub CLI: create an empty public repository on github.com, then
`git remote add origin https://github.com/<GITHUB_USER>/<REPO_NAME>.git` and `git push -u origin main`.

## 3. Release with the model weights

```bash
gh release create v1.0.0 models/best_model.pth --title "v1.0.0" --notes "Code and derived data for the submitted COMPAG manuscript. Asset: best_model.pth (UNet++ / EfficientNet-B3, epoch 17), SHA-256 be8c0168b95af61aaac115635ec7b53b66b75f162c6a00f2697b40ab9a79a7d6."
```

## 4. Fill in the repository URL

Replace every `<REPO_URL>` (README.md, CITATION.cff) with `https://github.com/<GITHUB_USER>/<REPO_NAME>`:

```bash
grep -rl "<REPO_URL>" . | xargs sed -i '' 's#<REPO_URL>#https://github.com/<GITHUB_USER>/<REPO_NAME>#g'
git commit -am "Add repository URL" && git push
```

Optional: archive the release on Zenodo (GitHub integration) to get a DOI for the Data availability statement.

## 5. Update the paper after the repository exists

- Data availability statement: give the repository URL (and the Zenodo DOI if made) for the code, the model weights
  (Release v1.0.0) and the derived tables; keep "available on request" for UAV imagery, field surveys (including the
  t50 table), RTK positions, the climate station record and the local-frame origin of the coordinates.
- Code availability / software statement, if the journal form asks for it: same URL, MIT (code) and CC BY 4.0 (data).
- Cover letter or highlights: no change needed.

## Kept outside the repository

The origin of the local coordinate frame is not in this folder. Keep it with the restricted data and copy it to
`data_restricted/local_origin.json` only on a machine that runs the mosaic or field-record scripts.

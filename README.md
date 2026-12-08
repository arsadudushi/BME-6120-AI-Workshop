# Agentic AI session TA

Template repository for the BME 6120 Project 4 agentic AI session.

**Homework assignment (due Dec 8, 2026):** [docs/homework-before-session-2.md](docs/homework-before-session-2.md)

Opening a GitHub Codespace from this repo builds the dev container defined in
[`.devcontainer/devcontainer.json`](.devcontainer/devcontainer.json), so every student gets the
same environment:

- Python 3.12, with numpy, pandas, scipy, matplotlib, seaborn, statsmodels, scikit-learn and
  ipykernel (versions pinned in [`requirements.txt`](requirements.txt))
- Node.js
- Claude Code (`claude`)
- GitHub Copilot CLI (`copilot`)
- OpenAI Codex CLI (`codex`)
- Google Antigravity CLI (`agy`)

## Open a codespace

Click **Use this template → Create a new repository** to make your own copy. Then, in your copy,
click **Code → Codespaces → Create codespace on main**. Do not open a codespace on this repository
itself: you cannot push to it.

## Status

Draft. The dev container was test-built on Nov 16, 2026, and all four agent CLIs installed.
`requirements.txt` was added on Nov 18 and test-installed on Python 3.12.

## Moore et al. 2025 Figure 3 reproduction

The Figure 3 workflow is kept separate from the authors' checkout so it never writes into their
`Figures/` directory. The author repository is already present locally; `scripts/get_data.sh`
reuses it, or clones it into the ignored `external/` directory only if the required inputs are
missing. Override its location with `MOORE_REPO=/path/to/2024_ngolab_cfRNA`.

From the project root, run:

```bash
bash scripts/get_data.sh
Rscript scripts/fig3_deconvolution.R
```

The script uses the authors' cf-normalization and TMM functions, selects the 29 CEDAR PDAC
biomarkers by Wilcoxon rank-sum test (FDR <= 0.05 after variance filtering), and runs seeded
per-sample nu-SVR deconvolution. It reads the HPA atlas directly from
`Analysis_Scripts/Tissue_RNA_Atlas.csv.gz`, avoiding the incorrect relative atlas path in the
authors' `main_script.R`. Requested `log1p()` counts and a linear SVM kernel are used; the authors'
deconvolution code misspells `kernel` as `kernal`, which otherwise leaves e1071's radial default
in effect.

Outputs are `figures/fig3a.{png,pdf}`, `figures/fig3b.{png,pdf}`, and reproducibility artifacts
under `results/` (DE genes, normalized matrix, proportions, coefficient matrices, comparison, and
`sessionInfo.txt`). `notebooks/reproduction.ipynb` displays the saved outputs with a Python 3
kernel and can be run top-to-bottom without rerunning the R analysis. The notebook and report
include the differences from the authors' published Figure 3.

`data/` and `external/` are gitignored. The Moore analysis files are tracked under
`moore2025_extended_analysis/`. The authors' existing figure files were backed up to
`external/author_Figures_backup/`.

## Moore et al. 2025 Figure 4 reproduction

After running the Figure 3 workflow above, run:

```bash
Rscript scripts/fig4_classifier.R
```

This reuses the saved 29-gene signature and normalized matrix. It uses the authors' diagnosis
groupings, random-forest settings, cross-validation function and fold-wise SMOTE helper, with
seed 5 checked against the authors' implementation and seeds 1–5 reported for variability.
The script writes Figures 4a, overall ROC, and age-bin ROC under `figures/`; per-sample scores,
seed-level AUCs, group summaries, and `sessionInfo()` are saved under `results/`. See
`results/fig4_comparison.md` for the published comparison and age-bin AUCs. Public metadata omit
sex, so the sex-stratified analysis is not reproduced; public age bins also differ from the
paper's individual-age cutoff.

`notebooks/reproduction.ipynb` displays the saved Figure 3 and Figure 4 outputs and comparison
reports without rerunning the R analyses.

To assemble the numbered, captioned panels into a figures page, run
`Rscript scripts/make_figure_page.R`; it writes `report/figures_page.pdf` and
`report/figures_page.png`.

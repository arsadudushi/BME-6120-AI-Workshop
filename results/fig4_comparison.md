# Figure 4 reproduction comparison

## Classifier and cross-validation

- Reused `results/de_genes.csv` and the saved CEDAR `results/normalized_matrix_log1p.rds` (29 genes; no normalization or DE recomputation).
- Reproduced the authors' three binary experiments: PDAC vs benign; PDAC vs benign/pancreatitis/IPMN (their `Group != "Other Cancer"` mask); and PDAC vs all five grouped diagnoses.
- Random forest: `mtry=1`, `replace=TRUE`, `nodesize=1`, `ntree=250`; 10-fold class-stratified out-of-fold PDAC probabilities.
- The authors' `k_fold_validation()` splits folds before invoking `multi_smote()` on `X_train`/`Y_train`, so it does not leak synthetic points into held-out folds. The fold-only SMOTE sanity check is therefore the authors' actual procedure and has the same AUC.
- The authors hardcode `set.seed(5)` in `k_fold_validation()`. The project-owned seeded adapter mirrors its folds, RF call, OOF predictions, and uses the authors' `multi_smote()` helper to report seeds 1–5; its seed-5 scores are checked against the author function.

## Overall AUC

| Experiment | Paper AUC | Ours seed 5 | Ours mean (SD), seeds 1–5 | 5-seed range | Fold-only SMOTE check |
| --- | ---: | ---: | ---: | ---: | ---: |
| PDAC vs Benign | 0.945 | 0.944 | 0.951 (0.007) | 0.944–0.961 | 0.944 |
| PDAC vs Non-Cancer | 0.965 | 0.958 | 0.957 (0.003) | 0.953–0.960 | 0.958 |
| PDAC vs All | 0.956 | 0.962 | 0.960 (0.006) | 0.951–0.967 | 0.962 |

Published overall AUCs (0.945, 0.965, 0.956) are reported in the article text and the authors' `Figures/AUC_train.svg`.

## Per-group sample sizes and median PDAC scores

Paper medians below are approximate values digitized from the authors' `AUC_train.svg`; ours are seed-5 out-of-fold medians. N is read from the public CEDAR metadata.

| Experiment | Diagnosis | N | Paper median (approx.) | Ours median |
| --- | --- | ---: | ---: | ---: |
| PDAC vs Benign | Benign | 48 | 0.140 | 0.124 |
| PDAC vs Benign | PDAC | 20 | 0.648 | 0.666 |
| PDAC vs Non-Cancer | Benign | 48 | 0.078 | 0.098 |
| PDAC vs Non-Cancer | Pancreatitis | 59 | 0.144 | 0.152 |
| PDAC vs Non-Cancer | IPMN | 16 | 0.106 | 0.110 |
| PDAC vs Non-Cancer | PDAC | 20 | 0.634 | 0.592 |
| PDAC vs All | Benign | 48 | 0.074 | 0.072 |
| PDAC vs All | Pancreatitis | 59 | 0.156 | 0.144 |
| PDAC vs All | IPMN | 16 | 0.113 | 0.108 |
| PDAC vs All | PDAC | 20 | 0.569 | 0.616 |
| PDAC vs All | Other Cancer | 10 | 0.056 | 0.080 |

## Age-stratified AUCs

The public `Age.at.Collection` field contains six bins: 35 or younger, 36–45, 46–55, 56–65, 66–75, and 76 or older. Published Figure 4c labels its split as 68 and older vs younger than 68; the article's Results text describes an age split at 66, while the author's plotting code defaults to a cutoff of 65 and labels it 66+. These source descriptions are inconsistent. The table below gives the published AUCs from the original figure SVG and our AUCs by the actual public bins.

### Published age split from Figure 4c

| Experiment | Paper ≥68 | Paper <68 |
| --- | ---: | ---: |
| PDAC vs Benign | 0.918 | 0.955 |
| PDAC vs Non-Cancer | 0.956 | 0.962 |
| PDAC vs All | 0.943 | 0.946 |

### Public age-bin results

| Experiment | Public age bin | N PDAC | N other | Seed 5 AUC | Mean AUC (SD), seeds 1–5 |
| --- | --- | ---: | ---: | ---: | ---: |
| PDAC vs Benign | 35 or younger | 0 | 5 | not estimable | not estimable |
| PDAC vs Benign | 36-45 | 0 | 9 | not estimable | not estimable |
| PDAC vs Benign | 46-55 | 1 | 9 | 1.000 | 1.000 (0.000) |
| PDAC vs Benign | 56-65 | 4 | 7 | 0.821 | 0.886 (0.039) |
| PDAC vs Benign | 66-75 | 10 | 16 | 0.894 | 0.903 (0.011) |
| PDAC vs Benign | 76 or older | 5 | 2 | 1.000 | 1.000 (0.000) |
| PDAC vs Non-Cancer | 35 or younger | 0 | 9 | not estimable | not estimable |
| PDAC vs Non-Cancer | 36-45 | 0 | 21 | not estimable | not estimable |
| PDAC vs Non-Cancer | 46-55 | 1 | 21 | 1.000 | 1.000 (0.000) |
| PDAC vs Non-Cancer | 56-65 | 4 | 25 | 0.930 | 0.909 (0.022) |
| PDAC vs Non-Cancer | 66-75 | 10 | 40 | 0.929 | 0.934 (0.013) |
| PDAC vs Non-Cancer | 76 or older | 5 | 7 | 1.000 | 1.000 (0.000) |
| PDAC vs All | 35 or younger | 0 | 10 | not estimable | not estimable |
| PDAC vs All | 36-45 | 0 | 23 | not estimable | not estimable |
| PDAC vs All | 46-55 | 1 | 23 | 1.000 | 1.000 (0.000) |
| PDAC vs All | 56-65 | 4 | 27 | 0.917 | 0.916 (0.011) |
| PDAC vs All | 66-75 | 10 | 43 | 0.938 | 0.932 (0.011) |
| PDAC vs All | 76 or older | 5 | 7 | 1.000 | 1.000 (0.000) |

## Limitations and differences

- Public metadata do not contain sex. No sex-stratified scores or AUCs were generated; the paper's sex panel cannot be reproduced without private metadata.
- Public age bins cannot reproduce the paper's individual-age cutoff. The 35-or-younger and 36–45 bins contain no CEDAR PDAC cases, so their age-specific AUCs are not estimable; the 46–55 bin contains only one PDAC case and is unstable.
- SMOTE is applied only to the training portion of each fold by the authors' code. Their helper balances the minority class per fold, so the number of synthetic PDAC samples is not a fixed 100 in every experiment/fold.
- AUC and score summaries vary across seeds because fold assignment, SMOTE interpolation, and random-forest sampling are stochastic. Five-seed means, SDs, and ranges are reported above and in `fig4_auc_by_seed.csv`.
- Figure 4a paper medians are approximate vector-plot digitizations; exact author source data for the boxplot were not present in the checkout.

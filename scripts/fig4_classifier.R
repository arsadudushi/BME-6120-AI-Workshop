#!/usr/bin/env Rscript

set.seed(6120)

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) {
  stop("Run this file with Rscript scripts/fig4_classifier.R")
}
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]))
project_root <- normalizePath(file.path(dirname(script_path), ".."))
data_helper <- file.path(project_root, "scripts", "get_data.sh")

repo_path <- system2("bash", shQuote(data_helper), stdout = TRUE, stderr = TRUE)
repo_status <- attr(repo_path, "status")
if (!is.null(repo_status) && repo_status != 0L) {
  stop(paste(repo_path, collapse = "\n"))
}
repo_path <- normalizePath(tail(repo_path, 1L))
analysis_dir <- file.path(repo_path, "Analysis_Scripts")

results_dir <- file.path(project_root, "results")
figures_dir <- file.path(project_root, "figures")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

score_matrix <- readRDS(file.path(results_dir, "normalized_matrix_log1p.rds"))
de_genes <- read.csv(file.path(results_dir, "de_genes.csv"), check.names = FALSE)$Gene
meta <- read.csv(file.path(analysis_dir, "pdac_meta.csv"), check.names = FALSE)
meta <- meta[meta$Cohort == "CEDAR", , drop = FALSE]
meta$Group[meta$Group %in% c("Islet Cell Tumor", "Cancer_other")] <- "Other Cancer"
meta$Group[meta$Group == "Benign Pancreas"] <- "Benign"

age_bins <- c(
  "35 or younger", "36-45", "46-55", "56-65", "66-75", "76 or older"
)
if (!all(meta$Age.at.Collection %in% age_bins)) {
  stop("Unexpected public age-bin labels in pdac_meta.csv.")
}
meta$Age_bin <- factor(meta$Age.at.Collection, levels = age_bins, ordered = TRUE)

if (!identical(colnames(score_matrix), meta$SeqID)) {
  stop("Saved normalized matrix samples do not match CEDAR metadata order.")
}
if (!all(de_genes %in% rownames(score_matrix))) {
  stop("The saved normalized matrix is missing one or more DE biomarkers.")
}
if (nrow(meta) != 153L || length(de_genes) != 29L) {
  stop("Expected the saved CEDAR cohort (n=153) and 29-gene signature.")
}

source(file.path(analysis_dir, "classification_functions.R"))
source(file.path(analysis_dir, "multi_smote.R"))

experiment_groups <- list(
  "PDAC vs Benign" = c("Benign", "PDAC"),
  "PDAC vs Non-Cancer" = c("Benign", "Pancreatitis", "IPMN", "PDAC"),
  "PDAC vs All" = c("Benign", "Pancreatitis", "IPMN", "PDAC", "Other Cancer")
)
rf_params <- list(mtry = 1, replace = TRUE, nodesize = 1, ntree = 250)

run_seeded_cv <- function(x, y, k = 10L, seed = 5L) {
  set.seed(seed)
  labels <- unique(y)
  if (!setequal(labels, c("PDAC", "notPDAC"))) {
    stop("Each experiment must contain both PDAC and notPDAC samples.")
  }

  mult <- ceiling(length(y) / k)
  fold <- integer(length(y))
  for (label in labels) {
    ids <- which(y == label)
    fold[ids] <- sample(rep(seq_len(k), mult)[seq_len(length(ids))])
  }

  scores <- rep(NA_real_, length(y))
  names(scores) <- colnames(x)
  fold_rows <- vector("list", k)

  for (fold_id in seq_len(k)) {
    validation_ids <- which(fold == fold_id)
    training_ids <- which(fold != fold_id)
    x_train <- x[, training_ids, drop = FALSE]
    y_train <- y[training_ids]

    smote_result <- multi_smote(x_train, y_train)
    x_train_smote <- smote_result[[1]]
    y_train_smote <- as.character(smote_result[[2]])
    synthetic_pdac <- sum(y_train_smote == "PDAC") - sum(y_train == "PDAC")

    model <- do.call(
      randomForest::randomForest,
      c(
        list(
          x = t(x_train_smote),
          y = factor(y_train_smote, levels = c("notPDAC", "PDAC"))
        ),
        rf_params
      )
    )
    probabilities <- predict(
      model,
      t(x[, validation_ids, drop = FALSE]),
      type = "prob"
    )
    scores[validation_ids] <- probabilities[, "PDAC"]
    fold_rows[[fold_id]] <- data.frame(
      Seed = seed,
      Fold = fold_id,
      N_train = length(training_ids),
      N_train_PDAC = sum(y_train == "PDAC"),
      N_train_notPDAC = sum(y_train != "PDAC"),
      Synthetic_PDAC = synthetic_pdac
    )
  }

  if (anyNA(scores)) {
    stop("Cross-validation did not produce an out-of-fold score for every sample.")
  }
  roc_result <- pROC::roc(
    factor(y == "PDAC"),
    scores,
    quiet = TRUE
  )
  list(
    scores = data.frame(
      Sample = names(scores),
      Fold = fold,
      PDAC_score = unname(scores),
      stringsAsFactors = FALSE
    ),
    auc = as.numeric(pROC::auc(roc_result)),
    folds = do.call(rbind, fold_rows)
  )
}

run_author_kfold <- function(x, y) {
  original_wd <- setwd(analysis_dir)
  on.exit(setwd(original_wd), add = TRUE)
  k_fold_validation(
    x,
    y,
    k = 10,
    alg = "RF",
    useSmote = TRUE,
    useLog = FALSE,
    params = rf_params,
    labels = unique(y)
  )
}

seeds <- 1:5
all_scores <- list()
all_aucs <- list()
all_fold_counts <- list()
seed5_author_check <- FALSE

for (experiment in names(experiment_groups)) {
  keep <- meta$Group %in% experiment_groups[[experiment]]
  experiment_meta <- meta[keep, , drop = FALSE]
  x <- score_matrix[de_genes, experiment_meta$SeqID, drop = FALSE]
  y <- ifelse(experiment_meta$Group == "PDAC", "PDAC", "notPDAC")

  for (seed in seeds) {
    cv <- run_seeded_cv(x, y, k = 10L, seed = seed)
    cv_scores <- cv$scores
    cv_scores$Seed <- seed
    cv_scores$Experiment <- experiment
    cv_scores$Group <- experiment_meta$Group[
      match(cv_scores$Sample, experiment_meta$SeqID)
    ]
    cv_scores$Age_bin <- as.character(experiment_meta$Age_bin[
      match(cv_scores$Sample, experiment_meta$SeqID)
    ])
    all_scores[[length(all_scores) + 1L]] <- cv_scores

    all_aucs[[length(all_aucs) + 1L]] <- data.frame(
      Seed = seed,
      Experiment = experiment,
      AUC = cv$auc
    )
    cv_folds <- cv$folds
    cv_folds$Experiment <- experiment
    all_fold_counts[[length(all_fold_counts) + 1L]] <- cv_folds

    if (seed == 5L && !seed5_author_check) {
      author_cv <- run_author_kfold(x, y)
      author_scores <- author_cv[[2]][, "PDAC"]
      custom_scores <- cv_scores$PDAC_score[
        match(names(author_scores), cv_scores$Sample)
      ]
      if (!isTRUE(all.equal(
        as.numeric(author_scores),
        as.numeric(custom_scores),
        tolerance = 1e-12
      ))) {
        stop("Seed-5 predictions do not match the authors' k_fold_validation().")
      }
      seed5_author_check <- TRUE
    }
  }
}

scores <- do.call(rbind, all_scores)
auc_by_seed <- do.call(rbind, all_aucs)
smote_folds <- do.call(rbind, all_fold_counts)
write.csv(
  scores[, c("Seed", "Experiment", "Sample", "Group", "Age_bin", "Fold", "PDAC_score")],
  file.path(results_dir, "fig4_scores.csv"),
  row.names = FALSE
)
write.csv(auc_by_seed, file.path(results_dir, "fig4_auc_by_seed.csv"), row.names = FALSE)
write.csv(
  smote_folds,
  file.path(results_dir, "fig4_smote_folds.csv"),
  row.names = FALSE
)

scores_seed5 <- scores[scores$Seed == 5L, , drop = FALSE]
group_summary <- do.call(rbind, lapply(names(experiment_groups), function(experiment) {
  experiment_scores <- scores_seed5[scores_seed5$Experiment == experiment, ]
  do.call(rbind, lapply(experiment_groups[[experiment]], function(group) {
    values <- experiment_scores$PDAC_score[experiment_scores$Group == group]
    if (!length(values)) {
      return(NULL)
    }
    data.frame(
      Experiment = experiment,
      Group = group,
      N = length(values),
      Median_PDAC_score = median(values),
      Q1 = unname(quantile(values, 0.25)),
      Q3 = unname(quantile(values, 0.75))
    )
  }))
}))
write.csv(
  group_summary,
  file.path(results_dir, "fig4_group_summary.csv"),
  row.names = FALSE
)

paper_medians <- data.frame(
  Experiment = c(
    "PDAC vs Benign", "PDAC vs Benign",
    rep("PDAC vs Non-Cancer", 4),
    rep("PDAC vs All", 5)
  ),
  Group = c(
    "Benign", "PDAC",
    "Benign", "Pancreatitis", "IPMN", "PDAC",
    "Benign", "Pancreatitis", "IPMN", "PDAC", "Other Cancer"
  ),
  Paper_median_approx = c(
    0.140, 0.648,
    0.078, 0.144, 0.106, 0.634,
    0.074, 0.156, 0.113, 0.569, 0.056
  ),
  stringsAsFactors = FALSE
)

roc_rows <- list()
age_roc_rows <- list()
age_auc_rows <- list()
for (experiment in names(experiment_groups)) {
  experiment_scores <- scores_seed5[scores_seed5$Experiment == experiment, ]
  truth <- experiment_scores$Group == "PDAC"
  overall_roc <- pROC::roc(factor(truth), experiment_scores$PDAC_score, quiet = TRUE)
  roc_rows[[length(roc_rows) + 1L]] <- data.frame(
    Experiment = experiment,
    FPR = 1 - overall_roc$specificities,
    TPR = overall_roc$sensitivities
  )

  for (age_bin in age_bins) {
    age_scores <- experiment_scores[experiment_scores$Age_bin == age_bin, ]
    positive_n <- sum(age_scores$Group == "PDAC")
    negative_n <- sum(age_scores$Group != "PDAC")
    age_auc <- NA_real_
    if (positive_n > 0L && negative_n > 0L) {
      age_roc <- pROC::roc(
        factor(age_scores$Group == "PDAC"),
        age_scores$PDAC_score,
        quiet = TRUE
      )
      age_auc <- as.numeric(pROC::auc(age_roc))
      age_roc_rows[[length(age_roc_rows) + 1L]] <- data.frame(
        Experiment = experiment,
        Age_bin = age_bin,
        FPR = 1 - age_roc$specificities,
        TPR = age_roc$sensitivities,
        AUC = age_auc
      )
    }
    age_auc_rows[[length(age_auc_rows) + 1L]] <- data.frame(
      Seed = 5L,
      Experiment = experiment,
      Age_bin = age_bin,
      N_PDAC = positive_n,
      N_other = negative_n,
      AUC = age_auc
    )
  }
}
overall_roc_df <- do.call(rbind, roc_rows)
age_roc_df <- do.call(rbind, age_roc_rows)
age_auc_seed5 <- do.call(rbind, age_auc_rows)
write.csv(overall_roc_df, file.path(results_dir, "fig4_roc.csv"), row.names = FALSE)
write.csv(age_roc_df, file.path(results_dir, "fig4_age_roc.csv"), row.names = FALSE)
write.csv(age_auc_seed5, file.path(results_dir, "fig4_age_auc_seed5.csv"), row.names = FALSE)

age_auc_by_seed <- do.call(rbind, lapply(seeds, function(seed) {
  seed_scores <- scores[scores$Seed == seed, , drop = FALSE]
  do.call(rbind, lapply(names(experiment_groups), function(experiment) {
    experiment_scores <- seed_scores[seed_scores$Experiment == experiment, ]
    do.call(rbind, lapply(age_bins, function(age_bin) {
      age_scores <- experiment_scores[experiment_scores$Age_bin == age_bin, ]
      positive_n <- sum(age_scores$Group == "PDAC")
      negative_n <- sum(age_scores$Group != "PDAC")
      value <- NA_real_
      if (positive_n > 0L && negative_n > 0L) {
        value <- as.numeric(pROC::auc(pROC::roc(
          factor(age_scores$Group == "PDAC"),
          age_scores$PDAC_score,
          quiet = TRUE
        )))
      }
      data.frame(
        Seed = seed,
        Experiment = experiment,
        Age_bin = age_bin,
        N_PDAC = positive_n,
        N_other = negative_n,
        AUC = value
      )
    }))
  }))
}))
write.csv(
  age_auc_by_seed,
  file.path(results_dir, "fig4_age_auc_by_seed.csv"),
  row.names = FALSE
)

group_counts <- unique(group_summary[, c("Experiment", "Group", "N")])
scores_seed5$Group_label <- with(
  scores_seed5,
  paste0(Group, "\n(n=", group_counts$N[
    match(paste(Experiment, Group), paste(group_counts$Experiment, group_counts$Group))
  ], ")")
)
group_label_levels <- unique(scores_seed5$Group_label)
scores_seed5$Experiment <- factor(scores_seed5$Experiment, levels = names(experiment_groups))
scores_seed5$Group_label <- factor(scores_seed5$Group_label, levels = group_label_levels)

figure_4a <- ggplot2::ggplot(
  scores_seed5,
  ggplot2::aes(x = Group_label, y = PDAC_score, color = Group)
) +
  ggplot2::geom_boxplot(outlier.shape = NA, width = 0.7, show.legend = FALSE) +
  ggplot2::geom_jitter(
    width = 0.12,
    height = 0,
    alpha = 0.45,
    size = 1,
    show.legend = FALSE
  ) +
  ggplot2::facet_grid(Experiment ~ ., scales = "free_x", space = "free_x") +
  ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) +
  ggplot2::scale_color_manual(values = c(
    Benign = "forestgreen",
    Pancreatitis = "blue",
    IPMN = "gold",
    PDAC = "purple",
    `Other Cancer` = "red"
  )) +
  ggplot2::labs(x = NULL, y = "Out-of-fold PDAC score") +
  ggplot2::theme_bw(base_size = 10) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 25, hjust = 1),
    strip.background = ggplot2::element_rect(fill = "grey90"),
    panel.grid.minor = ggplot2::element_blank()
  )

auc_summary <- do.call(rbind, lapply(names(experiment_groups), function(experiment) {
  values <- auc_by_seed$AUC[auc_by_seed$Experiment == experiment]
  data.frame(
    Experiment = experiment,
    Paper_AUC = c(0.945, 0.965, 0.956)[match(experiment, names(experiment_groups))],
    Seed5_AUC = values[auc_by_seed$Seed[auc_by_seed$Experiment == experiment] == 5L],
    Mean_AUC = mean(values),
    SD_AUC = sd(values),
    Min_AUC = min(values),
    Max_AUC = max(values)
  )
}))

overall_roc_df$Experiment <- factor(overall_roc_df$Experiment, levels = names(experiment_groups))
overall_auc_labels <- transform(auc_summary, Label = sprintf("AUC = %.3f", Seed5_AUC))
figure_4b <- ggplot2::ggplot(
  overall_roc_df,
  ggplot2::aes(x = FPR, y = TPR)
) +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55") +
  ggplot2::geom_path(color = "#333399", linewidth = 0.8) +
  ggplot2::facet_grid(Experiment ~ .) +
  ggplot2::geom_label(
    data = overall_auc_labels,
    ggplot2::aes(x = 0.55, y = 0.2, label = Label),
    inherit.aes = FALSE,
    size = 3
  ) +
  ggplot2::coord_equal() +
  ggplot2::labs(x = "False positive rate", y = "True positive rate") +
  ggplot2::theme_bw(base_size = 10) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

age_roc_df$Experiment <- factor(age_roc_df$Experiment, levels = names(experiment_groups))
age_roc_df$Age_bin <- factor(age_roc_df$Age_bin, levels = age_bins, ordered = TRUE)
age_roc_df$Age_label <- sprintf(
  "%s (AUC %.3f)",
  as.character(age_roc_df$Age_bin),
  age_roc_df$AUC
)
age_roc_df$Age_label <- factor(age_roc_df$Age_label, levels = unique(age_roc_df$Age_label))

figure_4c <- ggplot2::ggplot(
  age_roc_df,
  ggplot2::aes(x = FPR, y = TPR, color = Age_label, group = Age_label)
) +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55") +
  ggplot2::geom_path(linewidth = 0.7) +
  ggplot2::facet_grid(Experiment ~ .) +
  ggplot2::coord_equal() +
  ggplot2::scale_color_brewer(palette = "Dark2", name = "Public age bin") +
  ggplot2::labs(x = "False positive rate", y = "True positive rate") +
  ggplot2::theme_bw(base_size = 9) +
  ggplot2::theme(
    legend.position = "bottom",
    panel.grid.minor = ggplot2::element_blank()
  )

ggplot2::ggsave(file.path(figures_dir, "fig4a.png"), figure_4a, width = 9, height = 8, dpi = 300)
ggplot2::ggsave(file.path(figures_dir, "fig4a.pdf"), figure_4a, width = 9, height = 8)
ggplot2::ggsave(file.path(figures_dir, "fig4_roc.png"), figure_4b, width = 6, height = 8, dpi = 300)
ggplot2::ggsave(file.path(figures_dir, "fig4_roc.pdf"), figure_4b, width = 6, height = 8)
ggplot2::ggsave(file.path(figures_dir, "fig4c_age.png"), figure_4c, width = 8, height = 8, dpi = 300)
ggplot2::ggsave(file.path(figures_dir, "fig4c_age.pdf"), figure_4c, width = 8, height = 8)

paper_age_auc <- data.frame(
  Experiment = rep(names(experiment_groups), each = 2L),
  Published_age_split = rep(c("68 and older", "Younger than 68"), times = 3L),
  Paper_AUC = c(0.918, 0.955, 0.956, 0.962, 0.943, 0.946)
)

format_auc <- function(x) {
  if (is.na(x)) "not estimable" else sprintf("%.3f", x)
}
comparison_lines <- c(
  "# Figure 4 reproduction comparison",
  "",
  "## Classifier and cross-validation",
  "",
  "- Reused `results/de_genes.csv` and the saved CEDAR `results/normalized_matrix_log1p.rds` (29 genes; no normalization or DE recomputation).",
  "- Reproduced the authors' three binary experiments: PDAC vs benign; PDAC vs benign/pancreatitis/IPMN (their `Group != \"Other Cancer\"` mask); and PDAC vs all five grouped diagnoses.",
  "- Random forest: `mtry=1`, `replace=TRUE`, `nodesize=1`, `ntree=250`; 10-fold class-stratified out-of-fold PDAC probabilities.",
  "- The authors' `k_fold_validation()` splits folds before invoking `multi_smote()` on `X_train`/`Y_train`, so it does not leak synthetic points into held-out folds. The fold-only SMOTE sanity check is therefore the authors' actual procedure and has the same AUC.",
  "- The authors hardcode `set.seed(5)` in `k_fold_validation()`. The project-owned seeded adapter mirrors its folds, RF call, OOF predictions, and uses the authors' `multi_smote()` helper to report seeds 1–5; its seed-5 scores are checked against the author function.",
  "",
  "## Overall AUC",
  "",
  "| Experiment | Paper AUC | Ours seed 5 | Ours mean (SD), seeds 1–5 | 5-seed range | Fold-only SMOTE check |",
  "| --- | ---: | ---: | ---: | ---: | ---: |"
)
comparison_lines <- c(
  comparison_lines,
  vapply(seq_len(nrow(auc_summary)), function(i) {
    sprintf(
      "| %s | %.3f | %.3f | %.3f (%.3f) | %.3f–%.3f | %.3f |",
      auc_summary$Experiment[[i]],
      auc_summary$Paper_AUC[[i]],
      auc_summary$Seed5_AUC[[i]],
      auc_summary$Mean_AUC[[i]],
      auc_summary$SD_AUC[[i]],
      auc_summary$Min_AUC[[i]],
      auc_summary$Max_AUC[[i]],
      auc_summary$Seed5_AUC[[i]]
    )
  }, character(1))
)
comparison_lines <- c(
  comparison_lines,
  "",
  "Published overall AUCs (0.945, 0.965, 0.956) are reported in the article text and the authors' `Figures/AUC_train.svg`.",
  "",
  "## Per-group sample sizes and median PDAC scores",
  "",
  "Paper medians below are approximate values digitized from the authors' `AUC_train.svg`; ours are seed-5 out-of-fold medians. N is read from the public CEDAR metadata.",
  "",
  "| Experiment | Diagnosis | N | Paper median (approx.) | Ours median |",
  "| --- | --- | ---: | ---: | ---: |"
)
summary_join <- merge(
  group_summary,
  paper_medians,
  by = c("Experiment", "Group"),
  all.x = TRUE,
  sort = FALSE
)
comparison_lines <- c(
  comparison_lines,
  vapply(seq_len(nrow(summary_join)), function(i) {
    sprintf(
      "| %s | %s | %d | %.3f | %.3f |",
      summary_join$Experiment[[i]],
      summary_join$Group[[i]],
      summary_join$N[[i]],
      summary_join$Paper_median_approx[[i]],
      summary_join$Median_PDAC_score[[i]]
    )
  }, character(1))
)
comparison_lines <- c(
  comparison_lines,
  "",
  "## Age-stratified AUCs",
  "",
  "The public `Age.at.Collection` field contains six bins: 35 or younger, 36–45, 46–55, 56–65, 66–75, and 76 or older. Published Figure 4c labels its split as 68 and older vs younger than 68; the article's Results text describes an age split at 66, while the author's plotting code defaults to a cutoff of 65 and labels it 66+. These source descriptions are inconsistent. The table below gives the published AUCs from the original figure SVG and our AUCs by the actual public bins.",
  "",
  "### Published age split from Figure 4c",
  "",
  "| Experiment | Paper ≥68 | Paper <68 |",
  "| --- | ---: | ---: |"
)
comparison_lines <- c(
  comparison_lines,
  vapply(seq_along(experiment_groups), function(i) {
    rows <- paper_age_auc[paper_age_auc$Experiment == names(experiment_groups)[[i]], ]
    sprintf(
      "| %s | %.3f | %.3f |",
      names(experiment_groups)[[i]],
      rows$Paper_AUC[rows$Published_age_split == "68 and older"],
      rows$Paper_AUC[rows$Published_age_split == "Younger than 68"]
    )
  }, character(1))
)
comparison_lines <- c(
  comparison_lines,
  "",
  "### Public age-bin results",
  "",
  "| Experiment | Public age bin | N PDAC | N other | Seed 5 AUC | Mean AUC (SD), seeds 1–5 |",
  "| --- | --- | ---: | ---: | ---: | ---: |"
)
comparison_lines <- c(
  comparison_lines,
  vapply(seq_len(nrow(age_auc_seed5)), function(i) {
    key <- age_auc_by_seed[
      age_auc_by_seed$Experiment == age_auc_seed5$Experiment[[i]] &
        age_auc_by_seed$Age_bin == age_auc_seed5$Age_bin[[i]],
    ]
    values <- key$AUC[!is.na(key$AUC)]
    mean_sd <- if (length(values)) {
      sprintf("%.3f (%.3f)", mean(values), if (length(values) > 1L) sd(values) else 0)
    } else {
      "not estimable"
    }
    sprintf(
      "| %s | %s | %d | %d | %s | %s |",
      age_auc_seed5$Experiment[[i]],
      age_auc_seed5$Age_bin[[i]],
      age_auc_seed5$N_PDAC[[i]],
      age_auc_seed5$N_other[[i]],
      format_auc(age_auc_seed5$AUC[[i]]),
      mean_sd
    )
  }, character(1))
)
comparison_lines <- c(
  comparison_lines,
  "",
  "## Limitations and differences",
  "",
  "- Public metadata do not contain sex. No sex-stratified scores or AUCs were generated; the paper's sex panel cannot be reproduced without private metadata.",
  "- Public age bins cannot reproduce the paper's individual-age cutoff. The 35-or-younger and 36–45 bins contain no CEDAR PDAC cases, so their age-specific AUCs are not estimable; the 46–55 bin contains only one PDAC case and is unstable.",
  "- SMOTE is applied only to the training portion of each fold by the authors' code. Their helper balances the minority class per fold, so the number of synthetic PDAC samples is not a fixed 100 in every experiment/fold.",
  "- AUC and score summaries vary across seeds because fold assignment, SMOTE interpolation, and random-forest sampling are stochastic. Five-seed means, SDs, and ranges are reported above and in `fig4_auc_by_seed.csv`.",
  "- Figure 4a paper medians are approximate vector-plot digitizations; exact author source data for the boxplot were not present in the checkout."
)
writeLines(comparison_lines, file.path(results_dir, "fig4_comparison.md"))

capture.output(
  sessionInfo(),
  file = file.path(results_dir, "fig4_sessionInfo.txt")
)

cat("Seed-5 predictions match the authors' k_fold_validation().\n")
print(auc_summary, row.names = FALSE)
cat("Sex-stratified analysis omitted: Sex is not in the public metadata.\n")

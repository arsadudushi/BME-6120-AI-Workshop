#!/usr/bin/env Rscript

required_packages <- c(
  "ggplot2", "cowplot", "pROC", "randomForest", "e1071", "MASS",
  "smotefamily"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop(
    "Install the required R packages before running this script: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) > 0) {
  script_path <- normalizePath(sub("^--file=", "", script_arg[1]))
  script_dir <- dirname(script_path)
} else {
  script_dir <- getwd()
}
setwd(script_dir)

args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args) > 0) args[1] else "../Figures/figures_5_6"
if (!dir.exists(output_dir) &&
    !dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) {
  stop("Could not create output directory: ", output_dir, call. = FALSE)
}
source_data_dir <- file.path(output_dir, "source_data")
if (!dir.exists(source_data_dir) &&
    !dir.create(source_data_dir, recursive = TRUE, showWarnings = FALSE)) {
  stop("Could not create source-data directory: ", source_data_dir, call. = FALSE)
}

source("DE_wilcox.R")
source("classification_functions.R")

meta <- read.csv("pdac_meta.csv", stringsAsFactors = FALSE)
counts <- as.matrix(read.csv(
  "normalized_pdac_genecount.csv.gz",
  row.names = 1,
  check.names = FALSE
))
if (anyDuplicated(meta$SeqID) || anyDuplicated(colnames(counts))) {
  stop("Sample IDs must be unique in the metadata and count matrix.", call. = FALSE)
}
if (!all(meta$SeqID %in% colnames(counts))) {
  stop("The normalized count matrix is missing metadata sample IDs.", call. = FALSE)
}
counts <- counts[, meta$SeqID, drop = FALSE]
if (!identical(colnames(counts), meta$SeqID)) {
  stop("Could not align normalized counts with metadata rows.", call. = FALSE)
}

meta$Group[meta$Group %in% c("Islet Cell Tumor", "Cancer_other")] <- "Other Cancer"
meta$Group[meta$Group == "Benign Pancreas"] <- "Benign"
group_levels <- c("Benign", "Pancreatitis", "IPMN", "PDAC", "Other Cancer")
group_colors <- c(
  Benign = "forestgreen",
  Pancreatitis = "blue",
  IPMN = "gold",
  PDAC = "purple",
  `Other Cancer` = "red"
)
experiment_levels <- c("PDAC vs Benign", "PDAC vs Non-Cancer", "PDAC vs All")
method_levels <- c("CA19-9", "Genes", "Genes+CA19-9")

train_ids <- meta$Cohort == "CEDAR"
val_ids <- meta$Cohort == "BCC"
if (!any(train_ids) || !any(val_ids)) {
  stop("Metadata must contain both CEDAR and BCC cohorts.", call. = FALSE)
}

train_counts <- counts[, train_ids, drop = FALSE]
val_counts <- counts[, val_ids, drop = FALSE]
variable_genes <- apply(train_counts, 1, var) > 1
train_counts <- train_counts[variable_genes, , drop = FALSE]
val_counts <- val_counts[variable_genes, , drop = FALSE]
de <- DE_wilcox(train_counts, meta$Group[train_ids] == "PDAC")
de_fdr <- suppressWarnings(as.numeric(as.character(de$FDR)))
de_genes <- as.character(de$genes[!is.na(de_fdr) & de_fdr < 0.05])
de_genes <- intersect(de_genes, rownames(train_counts))
if (length(de_genes) == 0) {
  stop("No genes passed the training-set FDR threshold of 0.05.", call. = FALSE)
}

model_params <- list(mtry = 1, replace = TRUE, nodesize = 1, ntree = 250)

prediction_table <- function(model, sample_metadata, experiment, method, cohort) {
  predictions <- model[[2]]
  sample_index <- match(rownames(predictions), sample_metadata$SeqID)
  if (anyNA(sample_index)) {
    stop("Prediction sample IDs do not match metadata.", call. = FALSE)
  }
  data.frame(
    SeqID = sample_metadata$SeqID[sample_index],
    Group = sample_metadata$Group[sample_index],
    Cohort = cohort,
    Experiment = experiment,
    Method = method,
    Score = as.numeric(predictions[, "PDAC"]),
    stringsAsFactors = FALSE
  )
}

classification_suite <- function(x_train, x_val, metadata_train, metadata_val) {
  labels_train <- ifelse(metadata_train$Group == "PDAC", "PDAC", "notPDAC")
  labels_val <- ifelse(metadata_val$Group == "PDAC", "PDAC", "notPDAC")
  classifier_suite(
    x_train,
    labels_train,
    metadata_train,
    x_val,
    labels_val,
    metadata_val,
    params = model_params
  )
}

make_roc <- function(response, score) {
  pROC::roc(
    factor(response, levels = c(FALSE, TRUE)),
    score,
    quiet = TRUE
  )
}

roc_statistics <- function(roc_object) {
  ci <- as.numeric(pROC::ci.auc(roc_object, method = "delong"))
  auc_value <- as.numeric(pROC::auc(roc_object))
  auc_variance <- as.numeric(pROC::var(roc_object, method = "delong"))
  p_value <- if (is.finite(auc_variance) && auc_variance > 0) {
    2 * pnorm(-abs((auc_value - 0.5) / sqrt(auc_variance)))
  } else if (auc_value == 0.5) {
    1
  } else {
    0
  }
  c(AUC = auc_value, CI_low = ci[1], CI_high = ci[3], p_value = p_value)
}

write_table <- function(data, filename) {
  write.csv(data, file.path(source_data_dir, filename), row.names = FALSE)
}

### Figure 5: BCC validation classifiers, age-stratified ROC and score tests ###
fig5_results <- classification_suite(
  train_counts[de_genes, , drop = FALSE],
  val_counts[de_genes, , drop = FALSE],
  meta[train_ids, , drop = FALSE],
  meta[val_ids, , drop = FALSE]
)
fig5_models <- fig5_results[4:6]
names(fig5_models) <- experiment_levels

fig5_scores <- do.call(rbind, lapply(seq_along(fig5_models), function(i) {
  model <- fig5_models[[i]]
  model_meta <- meta[val_ids, , drop = FALSE]
  prediction_table(model, model_meta, experiment_levels[i], "Genes", "BCC")
}))
fig5_scores$Experiment <- factor(fig5_scores$Experiment, levels = experiment_levels)
fig5_scores$Group <- factor(fig5_scores$Group, levels = group_levels)

comparison_rows <- list()
for (experiment in experiment_levels) {
  exp_data <- fig5_scores[fig5_scores$Experiment == experiment, , drop = FALSE]
  pdac_scores <- exp_data$Score[exp_data$Group == "PDAC"]
  comparison_groups <- setdiff(unique(as.character(exp_data$Group)), "PDAC")
  comparisons <- lapply(comparison_groups, function(group) {
    group_scores <- exp_data$Score[exp_data$Group == group]
    test <- wilcox.test(pdac_scores, group_scores, exact = FALSE)
    data.frame(
      Experiment = experiment,
      Group = group,
      n_PDAC = length(pdac_scores),
      n_comparison = length(group_scores),
      p_value = test$p.value
    )
  })
  if (length(comparisons) > 0) {
    experiment_stats <- do.call(rbind, comparisons)
    experiment_stats$p_holm <- p.adjust(experiment_stats$p_value, method = "holm")
    comparison_rows[[experiment]] <- experiment_stats
  }
}
fig5_score_stats <- do.call(rbind, comparison_rows)
fig5_score_stats$label <- paste0(
  "p=", formatC(fig5_score_stats$p_holm, format = "e", digits = 1)
)
write_table(fig5_scores, "fig_5_prediction_scores.csv")
write_table(fig5_score_stats, "fig_5_score_wilcoxon.csv")

age_bands <- as.character(meta$Age.at.Collection[val_ids])
known_age <- !is.na(age_bands)
age_splits <- list(
  "All" = rep(TRUE, sum(val_ids)),
  "66 and Older" = age_bands %in% c("66-75", "76 or older"),
  "Younger than 66" = age_bands %in% c(
    "35 or younger", "36-45", "46-55", "56-65"
  )
)
if (any(!known_age)) {
  age_splits[["66 and Older"]][!known_age] <- FALSE
  age_splits[["Younger than 66"]][!known_age] <- FALSE
}

roc_rows <- list()
auc_rows <- list()
row_index <- 1
auc_index <- 1
for (experiment in experiment_levels) {
  exp_data <- fig5_scores[fig5_scores$Experiment == experiment, , drop = FALSE]
  for (age_name in names(age_splits)) {
    age_keep <- age_splits[[age_name]][match(exp_data$SeqID, meta$SeqID[val_ids])]
    keep <- !is.na(age_keep) & age_keep
    response <- exp_data$Group[keep] == "PDAC"
    if (length(unique(response)) < 2) {
      next
    }
    roc_object <- make_roc(response, exp_data$Score[keep])
    coords <- data.frame(
      FPR = 1 - as.numeric(roc_object$specificities),
      TPR = as.numeric(roc_object$sensitivities),
      Experiment = experiment,
      Age = age_name
    )
    roc_rows[[row_index]] <- coords
    row_index <- row_index + 1
    stats <- roc_statistics(roc_object)
    auc_rows[[auc_index]] <- data.frame(
      Experiment = experiment,
      Age = age_name,
      n = sum(keep),
      AUC = stats["AUC"],
      CI_low = stats["CI_low"],
      CI_high = stats["CI_high"],
      p_value = stats["p_value"]
    )
    auc_index <- auc_index + 1
  }
}
fig5_roc <- do.call(rbind, roc_rows)
fig5_auc_stats <- do.call(rbind, auc_rows)
fig5_auc_stats$p_holm <- p.adjust(fig5_auc_stats$p_value, method = "holm")
fig5_auc_stats$Experiment <- factor(fig5_auc_stats$Experiment, levels = experiment_levels)
fig5_auc_stats$Age <- factor(
  fig5_auc_stats$Age,
  levels = c("All", "66 and Older", "Younger than 66")
)
fig5_auc_stats$label <- sprintf(
  "%s: AUC %.3f (95%% CI %.2f-%.2f), Holm p %.2g",
  fig5_auc_stats$Age,
  fig5_auc_stats$AUC,
  fig5_auc_stats$CI_low,
  fig5_auc_stats$CI_high,
  fig5_auc_stats$p_holm
)
write_table(fig5_auc_stats, "fig_5_auc_statistics.csv")

fig5_score_plot <- ggplot2::ggplot(
  fig5_scores,
  ggplot2::aes(x = Group, y = Score, color = Group)
) +
  ggplot2::geom_boxplot(outlier.shape = NA, show.legend = FALSE) +
  ggplot2::geom_jitter(width = 0.18, size = 0.7, show.legend = FALSE) +
  ggplot2::geom_text(
    data = fig5_score_stats,
    ggplot2::aes(x = Group, y = 1.04, label = label),
    inherit.aes = FALSE,
    size = 2
  ) +
  ggplot2::scale_color_manual(values = group_colors, drop = FALSE) +
  ggplot2::facet_grid(rows = ggplot2::vars(Experiment)) +
  ggplot2::coord_cartesian(ylim = c(0, 1.14)) +
  ggplot2::labs(
    x = NULL,
    y = "PDAC score",
    caption = "Holm-adjusted Wilcoxon rank-sum p-values vs PDAC"
  ) +
  ggplot2::theme_bw(base_size = 8) +
  ggplot2::theme(
    legend.position = "none",
    axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
    panel.grid.minor = ggplot2::element_blank()
  )

fig5_roc_plot <- ggplot2::ggplot(
  fig5_roc,
  ggplot2::aes(x = FPR, y = TPR, color = Age, group = Age)
) +
  ggplot2::geom_path(linewidth = 0.55) +
  ggplot2::geom_abline(slope = 1, linetype = "dashed", color = "gray50") +
  ggplot2::geom_label(
    data = fig5_auc_stats,
    ggplot2::aes(x = 0.5, y = c(0.10, 0.20, 0.30)[as.integer(Age)], label = label, color = Age),
    inherit.aes = FALSE,
    size = 1.8,
    hjust = 0.5,
    show.legend = FALSE
  ) +
  ggplot2::scale_color_manual(values = c(
    "All" = "black",
    "66 and Older" = "seagreen",
    "Younger than 66" = "orangered"
  )) +
  ggplot2::scale_x_continuous(breaks = c(0, 0.5, 1)) +
  ggplot2::scale_y_continuous(breaks = c(0, 0.5, 1)) +
  ggplot2::facet_grid(rows = ggplot2::vars(Experiment)) +
  ggplot2::labs(
    x = "False positive rate",
    y = "True positive rate",
    color = "Age stratum",
    caption = "Age is grouped from the public metadata bands; sex is not available."
  ) +
  ggplot2::theme_bw(base_size = 8) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

fig5 <- cowplot::plot_grid(
  fig5_score_plot,
  fig5_roc_plot,
  nrow = 1,
  rel_widths = c(1.05, 1),
  labels = c("a", "b")
)
ggplot2::ggsave(
  file.path(output_dir, "fig_5_AUC_val.pdf"),
  fig5,
  width = 12,
  height = 7
)

### Figure 6: CA19-9, gene, and combined models ###
ca19_ids <- !is.na(meta$CA19_9)
ca19_train_ids <- train_ids & ca19_ids
ca19_val_ids <- val_ids & ca19_ids
if (!any(ca19_train_ids) || !any(ca19_val_ids)) {
  stop("Both cohorts need CA19-9 measurements to reproduce Figure 6.", call. = FALSE)
}

ca19_matrix <- function(ids) {
  matrix(
    meta$CA19_9[ids],
    nrow = 1,
    dimnames = list("CA19_9", meta$SeqID[ids])
  )
}

feature_sets <- list(
  "CA19-9" = list(
    train = rbind(Intercept = 1, ca19_matrix(ca19_train_ids)),
    val = rbind(Intercept = 1, ca19_matrix(ca19_val_ids))
  ),
  "Genes" = list(
    train = train_counts[de_genes, ca19_ids[train_ids], drop = FALSE],
    val = val_counts[de_genes, ca19_ids[val_ids], drop = FALSE]
  ),
  "Genes+CA19-9" = list(
    train = rbind(
      train_counts[de_genes, ca19_ids[train_ids], drop = FALSE],
      CA19_9 = meta$CA19_9[ca19_train_ids]
    ),
    val = rbind(
      val_counts[de_genes, ca19_ids[val_ids], drop = FALSE],
      CA19_9 = meta$CA19_9[ca19_val_ids]
    )
  )
)

fig6_train <- list()
fig6_val <- list()
for (method in method_levels) {
  method_fit <- classification_suite(
    feature_sets[[method]]$train,
    feature_sets[[method]]$val,
    meta[ca19_train_ids, , drop = FALSE],
    meta[ca19_val_ids, , drop = FALSE]
  )
  fig6_train[[method]] <- method_fit[1:3]
  fig6_val[[method]] <- method_fit[4:6]
}

cohort_models <- list(
  "CEDAR (cross-validation)" = fig6_train,
  "BCC (validation)" = fig6_val
)
fig6_auc_rows <- list()
fig6_roc_rows <- list()
fig6_delong_rows <- list()
fig6_score_rows <- list()
fig6_auc_index <- 1
fig6_roc_index <- 1
fig6_delong_index <- 1
fig6_score_index <- 1

for (cohort_name in names(cohort_models)) {
  is_train <- cohort_name == "CEDAR (cross-validation)"
  cohort_ids <- if (is_train) ca19_train_ids else ca19_val_ids
  cohort_meta <- meta[cohort_ids, , drop = FALSE]
  models_by_method <- cohort_models[[cohort_name]]
  for (experiment_index in seq_along(experiment_levels)) {
    experiment <- experiment_levels[experiment_index]
    roc_by_method <- list()
    for (method in method_levels) {
      model <- models_by_method[[method]][[experiment_index]]
      score_data <- prediction_table(
        model, cohort_meta, experiment, method, cohort_name
      )
      fig6_score_rows[[fig6_score_index]] <- score_data
      fig6_score_index <- fig6_score_index + 1

      response <- score_data$Group == "PDAC"
      roc_object <- make_roc(response, score_data$Score)
      roc_by_method[[method]] <- roc_object
      stats <- roc_statistics(roc_object)
      fig6_auc_rows[[fig6_auc_index]] <- data.frame(
        Cohort = cohort_name,
        Experiment = experiment,
        Method = method,
        n = length(response),
        AUC = stats["AUC"],
        CI_low = stats["CI_low"],
        CI_high = stats["CI_high"]
      )
      fig6_auc_index <- fig6_auc_index + 1
      fig6_roc_rows[[fig6_roc_index]] <- data.frame(
        FPR = 1 - as.numeric(roc_object$specificities),
        TPR = as.numeric(roc_object$sensitivities),
        Cohort = cohort_name,
        Experiment = experiment,
        Method = method
      )
      fig6_roc_index <- fig6_roc_index + 1
    }

    delong <- pROC::roc.test(
      roc_by_method[["CA19-9"]],
      roc_by_method[["Genes"]],
      method = "delong"
    )
    fig6_delong_rows[[fig6_delong_index]] <- data.frame(
      Cohort = cohort_name,
      Experiment = experiment,
      Comparison = "Genes vs CA19-9",
      p_value = delong$p.value
    )
    fig6_delong_index <- fig6_delong_index + 1
  }
}

fig6_auc_stats <- do.call(rbind, fig6_auc_rows)
fig6_roc <- do.call(rbind, fig6_roc_rows)
fig6_delong <- do.call(rbind, fig6_delong_rows)
fig6_scores <- do.call(rbind, fig6_score_rows)
fig6_scores$Experiment <- factor(fig6_scores$Experiment, levels = experiment_levels)
fig6_scores$Method <- factor(fig6_scores$Method, levels = method_levels)
fig6_roc$Experiment <- factor(fig6_roc$Experiment, levels = experiment_levels)
fig6_roc$Method <- factor(fig6_roc$Method, levels = method_levels)
fig6_delong$label <- ifelse(fig6_delong$p_value < 0.05, "*", "")
write_table(fig6_auc_stats, "fig_6_auc_statistics.csv")
write_table(fig6_delong, "fig_6_delong_tests.csv")
write_table(fig6_scores, "fig_6_prediction_scores.csv")

marker_rows <- list()
marker_stats_rows <- list()
marker_metric_rows <- list()
marker_index <- 1
for (cohort_name in c("CEDAR", "BCC")) {
  cohort_ids <- meta$Cohort == cohort_name & ca19_ids
  marker_meta <- meta[cohort_ids, , drop = FALSE]
  marker_score <- log(marker_meta$CA19_9)
  marker_rows[[marker_index]] <- data.frame(
    Cohort = cohort_name,
    Group = marker_meta$Group,
    Log_CA19_9 = marker_score
  )
  marker_index <- marker_index + 1

  pdac_scores <- marker_score[marker_meta$Group == "PDAC"]
  comparison_groups <- setdiff(unique(marker_meta$Group), "PDAC")
  tests <- lapply(comparison_groups, function(group) {
    group_scores <- marker_score[marker_meta$Group == group]
    test <- wilcox.test(pdac_scores, group_scores, exact = FALSE)
    data.frame(
      Cohort = cohort_name,
      Group = group,
      n_PDAC = length(pdac_scores),
      n_comparison = length(group_scores),
      p_value = test$p.value
    )
  })
  cohort_stats <- do.call(rbind, tests)
  cohort_stats$p_holm <- p.adjust(cohort_stats$p_value, method = "holm")
  cohort_stats$label <- paste0(
    "p=", formatC(cohort_stats$p_holm, format = "e", digits = 1)
  )
  marker_stats_rows[[cohort_name]] <- cohort_stats

  cutoff <- log(37)
  predicted_positive <- marker_score >= cutoff
  predicted_negative <- marker_score < cutoff
  marker_metric_rows[[cohort_name]] <- data.frame(
    Cohort = cohort_name,
    Cutoff_log_CA19_9 = cutoff,
    PPV = sum(marker_meta$Group == "PDAC" & predicted_positive) /
      sum(predicted_positive),
    NPV = sum(marker_meta$Group != "PDAC" & predicted_negative) /
      sum(predicted_negative),
    n = nrow(marker_meta)
  )
}
fig6_marker_data <- do.call(rbind, marker_rows)
fig6_marker_data$Group <- factor(fig6_marker_data$Group, levels = group_levels)
fig6_marker_stats <- do.call(rbind, marker_stats_rows)
fig6_marker_metrics <- do.call(rbind, marker_metric_rows)
write_table(fig6_marker_data, "fig_6_ca19_9_values.csv")
write_table(fig6_marker_stats, "fig_6_ca19_9_wilcoxon.csv")
write_table(fig6_marker_metrics, "fig_6_ca19_9_predictive_values.csv")

fig6_marker_plot <- ggplot2::ggplot(
  fig6_marker_data,
  ggplot2::aes(x = Group, y = Log_CA19_9, color = Group)
) +
  ggplot2::geom_boxplot(outlier.shape = NA, show.legend = FALSE) +
  ggplot2::geom_jitter(width = 0.16, size = 0.7, show.legend = FALSE) +
  ggplot2::geom_hline(yintercept = log(37), linetype = "dashed") +
  ggplot2::geom_text(
    data = fig6_marker_stats,
    ggplot2::aes(x = Group, y = Inf, label = label),
    inherit.aes = FALSE,
    vjust = 1.2,
    size = 2
  ) +
  ggplot2::geom_label(
    data = fig6_marker_metrics,
    ggplot2::aes(
      x = 2,
      y = Inf,
      label = sprintf("PPV %.3f | NPV %.3f", PPV, NPV)
    ),
    inherit.aes = FALSE,
    vjust = 2.6,
    size = 2
  ) +
  ggplot2::scale_color_manual(values = group_colors, drop = FALSE) +
  ggplot2::facet_grid(rows = ggplot2::vars(Cohort), scales = "free_x") +
  ggplot2::labs(
    x = NULL,
    y = "Log CA19-9",
    caption = "Dashed line: 37 U/mL; Holm-adjusted Wilcoxon rank-sum p-values vs PDAC"
  ) +
  ggplot2::theme_bw(base_size = 8) +
  ggplot2::theme(
    legend.position = "none",
    axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
    panel.grid.minor = ggplot2::element_blank()
  )

fig6_auc_labels <- merge(
  fig6_auc_stats,
  fig6_delong[, c("Cohort", "Experiment", "p_value")],
  by = c("Cohort", "Experiment"),
  suffixes = c("", "_delong")
)
fig6_auc_labels$label <- sprintf(
  "%s: %.3f%s",
  fig6_auc_labels$Method,
  fig6_auc_labels$AUC,
  ifelse(
    fig6_auc_labels$Method == "Genes" & fig6_auc_labels$p_value < 0.05,
    "*",
    ""
  )
)
fig6_auc_labels$label_y <- ifelse(
  fig6_auc_labels$Method == "CA19-9", 0.08,
  ifelse(fig6_auc_labels$Method == "Genes", 0.18, 0.28)
)
fig6_roc_plot <- ggplot2::ggplot(
  fig6_roc,
  ggplot2::aes(x = FPR, y = TPR, color = Method, group = Method)
) +
  ggplot2::geom_path(linewidth = 0.55) +
  ggplot2::geom_abline(slope = 1, linetype = "dashed", color = "gray50") +
  ggplot2::geom_label(
    data = fig6_auc_labels,
    ggplot2::aes(x = 0.5, y = label_y, label = label, color = Method),
    inherit.aes = FALSE,
    size = 2,
    show.legend = FALSE
  ) +
  ggplot2::scale_color_manual(values = c(
    "CA19-9" = "magenta",
    "Genes" = "black",
    "Genes+CA19-9" = "plum4"
  )) +
  ggplot2::scale_x_continuous(breaks = c(0, 0.5, 1)) +
  ggplot2::scale_y_continuous(breaks = c(0, 0.5, 1)) +
  ggplot2::facet_grid(rows = ggplot2::vars(Experiment), cols = ggplot2::vars(Cohort)) +
  ggplot2::labs(
    x = "False positive rate",
    y = "True positive rate",
    color = "Model",
    caption = "* DeLong test: Genes vs CA19-9, p < 0.05"
  ) +
  ggplot2::theme_bw(base_size = 8) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

fig6 <- cowplot::plot_grid(
  fig6_marker_plot,
  fig6_roc_plot,
  nrow = 1,
  rel_widths = c(0.9, 1.4),
  labels = c("a", "b")
)
ggplot2::ggsave(
  file.path(output_dir, "fig_6_CA19_9_comparison.pdf"),
  fig6,
  width = 12,
  height = 7
)

message("Figures and statistical results written to: ", normalizePath(output_dir))

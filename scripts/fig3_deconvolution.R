#!/usr/bin/env Rscript

set.seed(6120)

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) {
  stop("Run this file with Rscript scripts/fig3_deconvolution.R")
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

source(file.path(analysis_dir, "normalization.R"))
source(file.path(analysis_dir, "DE_wilcox.R"))

counts <- as.matrix(read.csv(
  file.path(analysis_dir, "pdac_genecount.csv.gz"),
  row.names = 1,
  check.names = FALSE
))
meta <- read.csv(file.path(analysis_dir, "pdac_meta.csv"), check.names = FALSE)
intrinsic_genes <- read.csv(
  file.path(analysis_dir, "updated_intrinsic.csv"),
  check.names = FALSE
)
intrinsic_genes <- intrinsic_genes[!is.na(intrinsic_genes$Intrinsic), ]

if (!identical(colnames(counts), meta$SeqID)) {
  stop("Count matrix columns do not match metadata SeqID order.")
}

meta$Group[meta$Group == "Islet Cell Tumor"] <- "Other Cancer"
meta$Group[meta$Group == "Cancer_other"] <- "Other Cancer"
meta$Group[meta$Group == "Benign Pancreas"] <- "Benign"

normalized_counts <- tmm(cf_norm(counts, intrinsic_genes))
log_counts <- log1p(normalized_counts)

is_cedar <- meta$Cohort == "CEDAR"
cedar_counts <- normalized_counts[, is_cedar, drop = FALSE]
cedar_log_counts <- log_counts[, is_cedar, drop = FALSE]
cedar_meta <- meta[is_cedar, , drop = FALSE]

gene_variance <- apply(cedar_counts, 1, var)
keep_genes <- gene_variance >= 1
de <- DE_wilcox(
  cedar_log_counts[keep_genes, , drop = FALSE],
  cedar_meta$Group == "PDAC"
)
de$LogFC <- as.numeric(de$LogFC)
de$LogCPM <- as.numeric(de$LogCPM)
de$PValue <- as.numeric(de$PValue)
de$FDR <- as.numeric(de$FDR)
de$Variance <- gene_variance[match(de$genes, names(gene_variance))]
significant_de <- de[!is.na(de$FDR) & de$FDR <= 0.05, , drop = FALSE]
significant_de <- significant_de[order(significant_de$FDR, significant_de$PValue), ]
names(significant_de)[names(significant_de) == "genes"] <- "Gene"

if (nrow(significant_de) != 29L) {
  warning(sprintf(
    "Expected 29 significant CEDAR biomarkers; found %d.",
    nrow(significant_de)
  ))
}

write.csv(
  significant_de,
  file.path(results_dir, "de_genes.csv"),
  row.names = FALSE
)
saveRDS(
  log_counts[, is_cedar, drop = FALSE],
  file.path(results_dir, "normalized_matrix_log1p.rds")
)

atlas <- as.matrix(read.csv(
  gzfile(file.path(analysis_dir, "Tissue_RNA_Atlas.csv.gz")),
  row.names = 1,
  check.names = FALSE
))
atlas_gene_universe <- rownames(atlas)
atlas[atlas < 1] <- 1
de_genes <- significant_de$Gene
atlas_genes <- intersect(de_genes, rownames(atlas))
if (length(atlas_genes) < 2L) {
  stop("Too few significant biomarkers are present in the HPA atlas.")
}
atlas <- atlas[atlas_genes, , drop = FALSE]

# This mirrors the authors' svm_decon(); their misspelled `kernal` argument
# silently selects e1071's default radial kernel instead of the stated linear kernel.
svm_decon_linear <- function(C, S, seed = 6120L) {
  result <- matrix(
    0,
    nrow = ncol(C),
    ncol = ncol(S),
    dimnames = list(colnames(C), colnames(S))
  )

  C <- scale(C)
  C[!is.finite(C)] <- 0
  S <- scale(S)
  S[!is.finite(S)] <- 0
  nu_values <- c(0.05, 0.1, 0.15, 0.25, 0.5, 0.75)

  for (i in seq_len(ncol(C))) {
    best_residual <- Inf
    best_coefficients <- NULL
    for (j in seq_along(nu_values)) {
      set.seed(seed + i * length(nu_values) + j)
      model <- e1071::svm(
        C[, i] ~ S,
        type = "nu-regression",
        kernel = "linear",
        nu = nu_values[[j]]
      )
      coefficients <- as.numeric(t(model$coefs) %*% model$SV)
      coefficients[coefficients < 0] <- 0
      coefficient_sum <- sum(coefficients)
      if (!is.finite(coefficient_sum) || coefficient_sum == 0) {
        stop(sprintf(
          "No positive tissue coefficients for sample %s at nu=%s.",
          colnames(C)[[i]],
          nu_values[[j]]
        ))
      }
      coefficients <- coefficients / coefficient_sum
      residual <- sum((C[, i] - S %*% coefficients)^2)
      if (residual < best_residual) {
        best_residual <- residual
        best_coefficients <- coefficients
      }
    }
    result[i, ] <- best_coefficients
  }
  result
}

sample_masks <- list(
  "All PDAC" = rep(TRUE, nrow(meta)),
  "No liver metastasis" = meta$Met_Site != "liver" | meta$Group != "PDAC",
  "Stage 1-2 PDAC" = !meta$Stage %in% c(3, 4) | meta$Group != "PDAC"
)

deconvolution <- lapply(sample_masks, function(sample_mask) {
  set.seed(6120)
  matrix <- log_counts[atlas_genes, sample_mask, drop = FALSE]
  coefficients <- svm_decon_linear(matrix, atlas, seed = 6120L)
  coefficients / rowSums(coefficients)
})

all_pdac <- deconvolution[["All PDAC"]]
all_meta <- meta[match(rownames(all_pdac), meta$SeqID), , drop = FALSE]
top_tissues <- c("liver", "small intestine", "lung", "gallbladder", "kidney")
if (!all(top_tissues %in% colnames(all_pdac))) {
  stop("The published Figure 3b tissue set is missing from deconvolution output.")
}

proportion_rows <- lapply(names(deconvolution), function(run_name) {
  coefficients <- deconvolution[[run_name]]
  run_meta <- meta[match(rownames(coefficients), meta$SeqID), , drop = FALSE]
  pdac_mean <- colMeans(coefficients[run_meta$Group == "PDAC", top_tissues, drop = FALSE])
  other_mean <- colMeans(coefficients[run_meta$Group != "PDAC", top_tissues, drop = FALSE])
  total <- pdac_mean + other_mean
  pdac_prop <- pdac_mean / total
  data.frame(
    Run = run_name,
    Tissue = top_tissues,
    PDAC_mean = unname(pdac_mean),
    Other_mean = unname(other_mean),
    PDAC = unname(pdac_prop),
    Other = unname(1 - pdac_prop),
    stringsAsFactors = FALSE
  )
})
proportions <- do.call(rbind, proportion_rows)
write.csv(
  proportions,
  file.path(results_dir, "fig3b_proportions.csv"),
  row.names = FALSE
)
saveRDS(
  deconvolution,
  file.path(results_dir, "deconvolution_coefficients.rds")
)

# The 24 HPA-present gene labels read from the authors' published Figure 3a SVG.
paper_panel_genes <- c(
  "THAP12", "RPS4X", "RPS13", "RPS14", "MYC", "FOXO1", "FAM117A",
  "RIOX1", "CD37", "TNFRSF13C", "PAX5", "MS4A1", "SMAD3", "USP9X",
  "USP9Y", "UTY", "GCLC", "LARP1B", "CRP", "SERPINA1", "ACOT12",
  "OR4K13", "RAB13", "AFMID"
)
paper_overlap <- intersect(paper_panel_genes, de_genes)
paper_missing_from_ours <- setdiff(paper_panel_genes, de_genes)
ours_not_in_paper_panel <- setdiff(de_genes, paper_panel_genes)
write.csv(
  data.frame(
    Gene = c(paper_panel_genes, ours_not_in_paper_panel),
    In_our_DE_set = c(
      paper_panel_genes %in% de_genes,
      rep(TRUE, length(ours_not_in_paper_panel))
    ),
    In_published_Fig3a_panel = c(
      rep(TRUE, length(paper_panel_genes)),
      rep(FALSE, length(ours_not_in_paper_panel))
    ),
    stringsAsFactors = FALSE
  ),
  file.path(results_dir, "paper_gene_comparison.csv"),
  row.names = FALSE
)

atlas_z <- atlas - rowMeans(atlas)
gene_sd <- apply(atlas_z, 1, sd)
gene_sd[gene_sd == 0] <- 1
atlas_z <- atlas_z / gene_sd
atlas_z[atlas_z > -min(atlas_z)] <- -min(atlas_z)
tissue_totals <- colSums(atlas_z)
top_heatmap_tissues <- names(sort(tissue_totals, decreasing = TRUE))[
  seq_len(min(29L, length(tissue_totals)))
]
heatmap_values <- t(atlas_z[, top_heatmap_tissues, drop = FALSE])
gene_order <- colnames(heatmap_values)[
  hclust(dist(t(heatmap_values)))$order
]
heatmap_data <- as.data.frame(as.table(heatmap_values), stringsAsFactors = FALSE)
names(heatmap_data) <- c("Tissue", "Gene", "Z")
heatmap_data$Tissue <- factor(heatmap_data$Tissue, levels = rev(top_heatmap_tissues))
heatmap_data$Gene <- factor(heatmap_data$Gene, levels = gene_order)

heatmap_plot <- ggplot2::ggplot(
  heatmap_data,
  ggplot2::aes(x = Gene, y = Tissue, fill = Z)
) +
  ggplot2::geom_tile() +
  ggplot2::scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "Z-score"
  ) +
  ggplot2::labs(
    title = "HPA tissue expression of PDAC cfRNA biomarkers",
    subtitle = sprintf(
      "%d DE biomarkers found in HPA; %d of 29 genes are not in the atlas",
      length(atlas_genes),
      length(setdiff(de_genes, atlas_genes))
    ),
    x = NULL,
    y = NULL
  ) +
  ggplot2::theme_minimal(base_size = 9) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.grid = ggplot2::element_blank(),
    legend.position = "right"
  )

bar_data <- do.call(rbind, lapply(seq_len(nrow(proportions)), function(i) {
  data.frame(
    Run = proportions$Run[[i]],
    Tissue = proportions$Tissue[[i]],
    Group = c("Other", "PDAC"),
    Proportion = c(proportions$Other[[i]], proportions$PDAC[[i]])
  )
}))
bar_data$Run <- factor(bar_data$Run, levels = names(sample_masks))
bar_data$Tissue <- factor(bar_data$Tissue, levels = top_tissues)
bar_data$Group <- factor(bar_data$Group, levels = c("Other", "PDAC"))

proportion_plot <- ggplot2::ggplot(
  bar_data,
  ggplot2::aes(x = Tissue, y = Proportion, fill = Group)
) +
  ggplot2::geom_col(width = 0.8) +
  ggplot2::facet_grid(Run ~ .) +
  ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "black") +
  ggplot2::scale_fill_manual(values = c(Other = "grey75", PDAC = "#A020F0")) +
  ggplot2::scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    expand = c(0, 0)
  ) +
  ggplot2::labs(
    title = "Relative tissue contribution by diagnosis",
    x = NULL,
    y = "Relative contribution",
    fill = "Group"
  ) +
  ggplot2::theme_minimal(base_size = 9) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_blank(),
    panel.spacing.y = grid::unit(0.2, "in"),
    strip.text.y = ggplot2::element_text(angle = 0)
  )

ggplot2::ggsave(
  file.path(figures_dir, "fig3a.png"),
  heatmap_plot,
  width = 11,
  height = 7,
  dpi = 300
)
ggplot2::ggsave(
  file.path(figures_dir, "fig3a.pdf"),
  heatmap_plot,
  width = 11,
  height = 7
)
ggplot2::ggsave(
  file.path(figures_dir, "fig3b.png"),
  proportion_plot,
  width = 8,
  height = 6,
  dpi = 300
)
ggplot2::ggsave(
  file.path(figures_dir, "fig3b.pdf"),
  proportion_plot,
  width = 8,
  height = 6
)

write.csv(
  data.frame(Tissue = top_heatmap_tissues, Total_Z = tissue_totals[top_heatmap_tissues]),
  file.path(results_dir, "fig3a_tissue_totals.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    Gene = de_genes,
    In_HPA = de_genes %in% atlas_gene_universe,
    stringsAsFactors = FALSE
  ),
  file.path(results_dir, "de_gene_hpa_presence.csv"),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(results_dir, "sessionInfo.txt")
)

paper_proportions <- data.frame(
  Run = rep(names(sample_masks), each = length(top_tissues)),
  Tissue = rep(top_tissues, times = length(sample_masks)),
  PDAC = c(
    0.8063, 0.6597, 0.6298, 0.6054, 0.5917,
    0.7956, 0.6521, 0.6254, 0.6052, 0.5901,
    0.6896, 0.5806, 0.5687, 0.5540, 0.5513
  )
)
comparison_rows <- lapply(names(sample_masks), function(run_name) {
  ours <- proportions[proportions$Run == run_name, ]
  paper <- paper_proportions[paper_proportions$Run == run_name, ]
  data.frame(
    Run = run_name,
    Tissue = top_tissues,
    Paper = paper$PDAC[match(top_tissues, paper$Tissue)],
    Ours = ours$PDAC[match(top_tissues, ours$Tissue)]
  )
})
comparison <- do.call(rbind, comparison_rows)
comparison$Difference <- comparison$Ours - comparison$Paper

comparison_lines <- c(
  "# Figure 3 reproduction comparison",
  "",
  "## Biomarker and tissue overlap",
  "",
  sprintf(
    "- Significant CEDAR biomarkers: **%d** (target: 29; FDR <= 0.05 after variance filtering).",
    nrow(significant_de)
  ),
  sprintf(
    "- Figure 3a published gene-label overlap: **%d/%d**; all %d DE genes are checked against the HPA atlas, with %d absent.",
    length(paper_overlap),
    length(paper_panel_genes),
    length(de_genes),
    length(setdiff(de_genes, atlas_gene_universe))
  ),
  sprintf(
    "- HPA-absent DE genes: %s.",
    paste(setdiff(de_genes, atlas_gene_universe), collapse = ", ")
  ),
  sprintf(
    "- Figure 3a top-29 HPA tissues, in order: %s.",
    paste(top_heatmap_tissues, collapse = ", ")
  ),
  "",
  "## Figure 3b PDAC relative proportions",
  "",
  "Published proportions are approximate values digitized from the authors' Figure 3 SVG (`Figures/biomarker_source.svg`). Shares are averaged within diagnosis, then normalized to PDAC + other diagnoses for each tissue.",
  "",
  "| Run | Tissue | Paper PDAC | Ours PDAC | Ours - paper |",
  "| --- | --- | ---: | ---: | ---: |"
)
comparison_lines <- c(
  comparison_lines,
  vapply(seq_len(nrow(comparison)), function(i) {
    sprintf(
      "| %s | %s | %.4f | %.4f | %+.4f |",
      comparison$Run[[i]],
      comparison$Tissue[[i]],
      comparison$Paper[[i]],
      comparison$Ours[[i]],
      comparison$Difference[[i]]
    )
  }, character(1))
)
comparison_lines <- c(
  comparison_lines,
  "",
  "## Reasons for differences",
  "",
  "- The authors' `deconvolve_cfRNA.R` passes `kernal=\"linear\"`; `e1071::svm()` expects `kernel`, so the published script silently uses its default radial kernel. This reproduction follows the requested linear kernel.",
  "- The requested analysis uses `log1p()` cf-normalized + TMM counts for the DE input and per-sample deconvolution. The authors' `main_script.R` sends the unlogged normalized matrix to `svm_decon()`, which changes the fitted coefficients.",
  "- DE selection is CEDAR-only as in the paper. Figure 3b deconvolution uses all 248 public samples (CEDAR and BCC), matching the authors' `dc_list`; non-PDAC diagnoses are retained in all three comparisons.",
  "- For direct comparison, Figure 3b uses the five tissues labeled in the published panel rather than dynamically reselecting tissues after changing the kernel and log transform.",
  "- The atlas is read from the repository's compressed `Analysis_Scripts/Tissue_RNA_Atlas.csv.gz`; no file is copied into or written over the authors' checkout."
)
writeLines(
  comparison_lines,
  file.path(results_dir, "fig3_comparison.md")
)

cat(sprintf(
  "DE genes: %d; HPA overlap: %d; published Figure 3a overlap: %d/%d\n",
  nrow(significant_de),
  length(atlas_genes),
  length(paper_overlap),
  length(paper_panel_genes)
))
cat(sprintf(
  "DE genes absent from HPA: %s\n",
  paste(setdiff(de_genes, atlas_genes), collapse = ", ")
))
cat(sprintf("Top 3b tissues: %s\n", paste(top_tissues, collapse = ", ")))

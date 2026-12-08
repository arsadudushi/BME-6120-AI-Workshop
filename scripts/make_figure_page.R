#!/usr/bin/env Rscript

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) {
  stop("Run this file with Rscript scripts/make_figure_page.R")
}
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]))
project_root <- normalizePath(file.path(dirname(script_path), ".."))
report_dir <- file.path(project_root, "report")
figures_dir <- file.path(project_root, "figures")

required_packages <- c("png", "gridExtra")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}

caption_path <- file.path(report_dir, "figure_captions.md")
caption_lines <- readLines(caption_path, warn = FALSE)
title_lines <- grep("^\\*\\*Figure [34]: .*\\*\\*$", caption_lines, value = TRUE)
panel_lines <- grep("^\\*\\*Fig\\. [34][abc]\\.\\*\\*", caption_lines, value = TRUE)
if (length(title_lines) != 2L || length(panel_lines) != 5L) {
  stop("Expected two figure titles and five panel captions in figure_captions.md.")
}

figure_titles <- sub("^\\*\\*(Figure [34]: .*?)\\*\\*$", "\\1", title_lines, perl = TRUE)
panel_labels <- sub("^\\*\\*(Fig\\. [34][abc])\\.\\*\\*.*$", "\\1", panel_lines)
panel_captions <- sub(
  "^\\*\\*Fig\\. [34][abc]\\.\\*\\*\\s*",
  "",
  panel_lines,
  perl = TRUE
)
panel_captions <- gsub("`", "", panel_captions)
panel_paths <- file.path(figures_dir, c(
  "fig3a.png", "fig3b.png", "fig4a.png", "fig4_roc.png", "fig4c_age.png"
))
names(panel_paths) <- c("Fig. 3a", "Fig. 3b", "Fig. 4a", "Fig. 4b", "Fig. 4c")
if (!identical(panel_labels, names(panel_paths))) {
  stop("Panel captions must be ordered Fig. 3a, 3b, 4a, 4b, 4c.")
}
if (!all(file.exists(panel_paths))) {
  stop("One or more reproduced panel images are missing.")
}

page_width <- 17
page_height <- 19.5

make_panel <- function(label, image_path, caption, cell_width, image_box_height) {
  image <- png::readPNG(image_path)
  aspect <- dim(image)[2] / dim(image)[1]
  box_aspect <- cell_width / image_box_height
  if (aspect >= box_aspect) {
    image_width <- 1
    image_height <- box_aspect / aspect
  } else {
    image_width <- aspect / box_aspect
    image_height <- 1
  }
  image_grob <- grid::rasterGrob(
    image,
    width = grid::unit(image_width, "npc"),
    height = grid::unit(image_height, "npc"),
    interpolate = TRUE
  )
  label_grob <- grid::textGrob(
    label,
    x = grid::unit(0.02, "npc"),
    y = grid::unit(0.98, "npc"),
    just = c("left", "top"),
    gp = grid::gpar(fontface = "bold", fontsize = 9)
  )
  caption_grob <- grid::textGrob(
    paste(strwrap(caption, width = 112), collapse = "\n"),
    x = grid::unit(0.02, "npc"),
    y = grid::unit(0.98, "npc"),
    just = c("left", "top"),
    gp = grid::gpar(fontsize = 8.5, lineheight = 1.05)
  )
  caption_block <- gridExtra::arrangeGrob(
    label_grob,
    caption_grob,
    ncol = 1,
    heights = c(0.18, 0.82)
  )
  gridExtra::arrangeGrob(
    image_grob,
    caption_block,
    ncol = 1,
    heights = c(0.68, 0.32)
  )
}

panels <- lapply(seq_along(panel_labels), function(i) {
  full_width <- i == 5L
  cell_width <- if (full_width) page_width else page_width / 2
  cell_height <- page_height * if (i <= 2L) 0.34 else 0.31
  make_panel(
    panel_labels[[i]],
    panel_paths[[i]],
    panel_captions[[i]],
    cell_width,
    cell_height * 0.68
  )
})
names(panels) <- panel_labels

title_grob <- function(text) {
  grid::textGrob(
    text,
    x = grid::unit(0.02, "npc"),
    just = "left",
    gp = grid::gpar(fontface = "bold", fontsize = 14)
  )
}
figure3 <- gridExtra::arrangeGrob(
  panels[["Fig. 3a"]],
  panels[["Fig. 3b"]],
  ncol = 2,
  top = title_grob(figure_titles[[1]])
)
figure4_top <- gridExtra::arrangeGrob(
  panels[["Fig. 4a"]],
  panels[["Fig. 4b"]],
  ncol = 2
)
figure4_bottom <- gridExtra::arrangeGrob(
  panels[["Fig. 4c"]],
  ncol = 1
)
figure4 <- gridExtra::arrangeGrob(
  figure4_top,
  figure4_bottom,
  ncol = 1,
  heights = c(0.5, 0.5),
  top = title_grob(figure_titles[[2]])
)
figure_page <- gridExtra::arrangeGrob(
  figure3,
  figure4,
  ncol = 1,
  heights = c(0.36, 0.64)
)

pdf_path <- file.path(report_dir, "figures_page.pdf")
png_path <- file.path(report_dir, "figures_page.png")
grDevices::pdf(pdf_path, width = page_width, height = page_height, useDingbats = FALSE)
grid::grid.newpage()
grid::grid.draw(figure_page)
grDevices::dev.off()
grDevices::png(
  png_path,
  width = page_width * 180,
  height = page_height * 180,
  res = 180
)
grid::grid.newpage()
grid::grid.draw(figure_page)
grDevices::dev.off()

cat("Wrote report/figures_page.pdf and report/figures_page.png\n")

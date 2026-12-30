# Supplementary Figure 1. Each label counts a mutually exclusive region.
suppressPackageStartupMessages({library(VennDiagram); library(grid)})
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Usage: Rscript overlap.R OUTPUT_DIR [dpi]")
dpi <- if (length(args) >= 2L) as.integer(args[2]) else 600L
input <- file.path(args[1], "tables", "S1_membership.csv")
x <- read.csv(input)
fig_dir <- file.path(args[1], "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
keys <- c("baseline_kidney", "longitudinal_kidney", "lipids", "blood_pressure")
stopifnot(!anyDuplicated(x$feature), all(x$n_groups == rowSums(x[keys])))
sets <- lapply(x[keys], function(flag) x$feature[flag == 1])
names(sets) <- c("Baseline\nkidney", "Longitudinal\nkidney", "Lipids", "Blood\npressure")
colors <- c("#27AE60", "#2980B9", "#E67E22", "#E74C3C")
invisible(futile.logger::flog.threshold(futile.logger::WARN, name = "VennDiagramLogger"))
venn <- venn.diagram(
  x = sets, filename = NULL, disable.logging = TRUE,
  cat.cex = 1.34, cat.fontfamily = "sans", cat.fontface = "bold",
  cat.col = c("#14864A", "#216B9F", "#B95B12", "#C13530"),
  cat.dist = c(.221, .221, .109, .109), fill = colors, alpha = .32,
  col = colors, lwd = 2.0, cex = 1.38, fontfamily = "sans", fontface = "bold",
  margin = .045, scaled = FALSE, euler.d = FALSE)
width <- 9.3
height <- 8.75
draw <- function() {
  grid.newpage()
  pushViewport(viewport(y = .462, height = 1.04))
  grid.draw(venn)
  popViewport()
  grid.text("Protein overlap across four phenotype groups", x = .5, y = .966,
            gp = gpar(fontsize = 21, fontfamily = "sans", fontface = "bold"))
  grid.text(sprintf("%s proteins met q < 0.05 for every trait in at least three groups",
                    format(sum(x$n_groups >= 3), big.mark = ",")),
            x = .5, y = .924, gp = gpar(fontsize = 14.5, fontfamily = "sans", col = "#404040"))
}
base <- file.path(fig_dir, "Supplementary_Figure_1")
if (capabilities("aqua")) {
  quartz(type = "pdf", file = paste0(base, ".pdf"), width = width, height = height, bg = "white")
} else {
  cairo_pdf(paste0(base, ".pdf"), width = width, height = height, bg = "white")
}
draw()
invisible(dev.off())
ragg::agg_png(paste0(base, ".png"), width = width, height = height, units = "in",
              res = dpi, background = "white")
draw()
invisible(dev.off())

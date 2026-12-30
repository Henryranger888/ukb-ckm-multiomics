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
names(sets) <- c("Baseline\nKidney", "Longitudinal\nKidney", "Lipids", "Blood\nPressure")
colors <- c("#27AE60", "#2980B9", "#E67E22", "#E74C3C")
invisible(futile.logger::flog.threshold(futile.logger::WARN, name = "VennDiagramLogger"))
venn <- venn.diagram(
  x = sets, filename = NULL, disable.logging = TRUE,
  cat.cex = 1.29, cat.fontfamily = "sans", cat.fontface = "bold",
  cat.col = c("#00AC49", "#1684C4", "#F37316", "#F43F2C"),
  cat.dist = c(.221, .221, .109, .109), fill = colors, alpha = .35,
  col = colors, lwd = 2.0, cex = 1.37, fontfamily = "sans", fontface = "bold",
  margin = .06, scaled = FALSE, euler.d = FALSE)
width <- 10
height <- 10
draw <- function() {
  grid.newpage()
  pushViewport(viewport(y = .368, height = 1.0))
  grid.draw(venn)
  popViewport()
  grid.text("Overlap of Significant Proteins Across Four Phenotype Groups", x = .5, y = .974,
            gp = gpar(fontsize = 18.2, fontfamily = "sans", fontface = "bold"))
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

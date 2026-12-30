# Measure enrichment relative to annotated genes on the tested protein panel.
# The all-annotated-gene background is a sensitivity analysis.
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(GO.db)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript overrepresentation.R OUTPUT_DIR KEGG_DIR")
out <- file.path(args[1], "tables")
file_key <- c("kegg_link_hsa_pathway.tsv", "kegg_list_pathway_hsa.tsv")
files <- file.path(args[2], file_key)
stopifnot(all(file.exists(files)))
save_csv <- function(x, name) {
  write.csv(x, file.path(out, name), row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
load_csv <- function(name) read.csv(file.path(out, name), stringsAsFactors = FALSE)
versions <- c("clusterProfiler", "org.Hs.eg.db", "AnnotationDbi", "GO.db", "VennDiagram")
save_csv(data.frame(package = c("R", versions), version = c(as.character(getRversion()),
          vapply(versions, function(n) as.character(packageVersion(n)), character(1)))),
         "R_versions.csv")
save_csv(data.frame(file = file_key, md5 = unname(tools::md5sum(files))), "pathway_versions.csv")

panel <- load_csv("clinical_q_and_kidney_logHR.csv")$feature
groups <- load_csv("input_groups.csv")
stopifnot(!anyDuplicated(panel), all(groups$protein %in% panel), !anyDuplicated(groups))
mapping <- clusterProfiler::bitr(panel, fromType = "SYMBOL", toType = "ENTREZID",
                                 OrgDb = org.Hs.eg.db, drop = FALSE)
mapping$ENTREZID <- as.character(mapping$ENTREZID)
stopifnot(setequal(panel, mapping$SYMBOL))
save_csv(mapping, "protein_mapping.csv")
map_ids <- function(symbols) {
  unique(na.omit(mapping$ENTREZID[mapping$SYMBOL %in% symbols]))
}
measured <- as.character(map_ids(panel))
symbol <- setNames(mapping$SYMBOL, mapping$ENTREZID)
ontology <- AnnotationDbi::Ontology(GO.db::GOTERM)
go_name <- AnnotationDbi::Term(GO.db::GOTERM)

# Build the same GOALL annotation used by enrichGO. Reading the public
# annotations locally avoids sending protein lists to an external service.
get_collection <- function(ont) {
  if (ont == "KEGG") {
    links <- read.delim(files[1], header = FALSE, quote = "", col.names = c("id", "gene"))
    desc <- read.delim(files[2], header = FALSE, quote = "", col.names = c("id", "description"))
    links$id <- sub("^path:", "", links$id)
    links$gene <- sub("^hsa:", "", links$gene)
    desc$id <- sub("^path:", "", desc$id)
    desc$description <- sub(" - Homo sapiens \\(human\\)$", "", desc$description)
    links <- unique(links[links$id %in% desc$id, ])
  } else {
    ids <- names(ontology)[!is.na(ontology) & ontology == ont]
    genes <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = ids, column = "ENTREZID",
                                    keytype = "GOALL", multiVals = "list")
    links <- data.frame(id = rep(names(genes), lengths(genes)),
                        gene = as.character(unlist(genes, use.names = FALSE)))
    links <- unique(links[!is.na(links$gene), ])
    desc <- data.frame(id = ids, description = unname(go_name[ids]))
  }
  list(links = links, desc = desc)
}

# Perform one independent BH correction for each group, background, and collection.
# Query and background denominators include genes with at least one annotation.
run_test <- function(analysis, group, ont, bg, collection, annotated) {
  symbols <- groups$protein[groups$Analysis == analysis & groups$Group == group]
  ids <- as.character(map_ids(symbols))
  universe <- if (bg == "Panel") intersect(annotated, measured) else annotated
  n <- length(intersect(ids, universe))
  N <- length(universe)
  x <- clusterProfiler::enricher(
    gene = ids, universe = universe,
    TERM2GENE = collection$links, TERM2NAME = collection$desc,
    minGSSize = 10, maxGSSize = 500, pAdjustMethod = "BH",
    pvalueCutoff = 1, qvalueCutoff = 1)
  meta <- data.frame(Analysis = analysis, Group = group, Background = bg,
                     Ontology = ont, n_proteins = length(symbols), n_entrez = length(ids),
                     n_annotated = n, N_background = N)
  meta$n_tested <- meta$n_q05 <- 0L
  meta$minimum_q <- NA_real_
  if (is.null(x) || !nrow(x@result)) return(list(meta = meta, terms = NULL))
  # Do not filter by the alternative qvalue estimator. The reported q is p.adjust.
  tab <- x@result[, c("ID", "Description", "GeneRatio", "BgRatio", "Count",
                      "pvalue", "p.adjust", "geneID")]
  stopifnot(all(as.integer(sub(".*/", "", tab$GeneRatio)) == n),
            all(as.integer(sub(".*/", "", tab$BgRatio)) == N),
            isTRUE(all.equal(unname(p.adjust(tab$pvalue, "BH")), unname(tab$p.adjust))))
  id_sets <- strsplit(tab$geneID, "/", fixed = TRUE)
  stopifnot(all(lengths(id_sets) == tab$Count), all(unlist(id_sets) %in% ids))
  tab$gene_symbols <- vapply(id_sets, function(v) paste(sort(symbol[v]), collapse = "/"),
                            character(1))
  tab$fold_enrichment <- tab$Count / n * N / as.integer(sub("/.*", "", tab$BgRatio))
  meta$n_tested <- nrow(tab)
  meta$n_q05 <- sum(tab$p.adjust < .05)
  meta$minimum_q <- min(tab$p.adjust)
  fields <- meta[rep(1L, nrow(tab)), c("Analysis", "Group", "Background", "Ontology")]
  list(meta = meta, terms = cbind(fields, tab))
}

backgrounds <- list()
runs <- list()
sets <- unique(groups[, c("Analysis", "Group")])
for (ont in c("BP", "MF", "KEGG")) {
  collection <- get_collection(ont)
  annotated <- sort(unique(collection$links$gene))
  backgrounds[[ont]] <- data.frame(Ontology = ont, ENTREZID = annotated,
                                     Panel = annotated %in% measured)
  for (i in seq_len(nrow(sets))) {
    for (bg in c("Panel", "Default")) {
      item <- run_test(sets$Analysis[i], sets$Group[i], ont, bg, collection, annotated)
      runs[[length(runs) + 1L]] <- item
      message(paste(item$meta[1, c("Analysis","Group","Background","Ontology","n_q05")],
                    collapse = " "))
    }
  }
}
bg <- do.call(rbind, backgrounds)
all_ids <- unique(bg$ENTREZID)
known <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = all_ids, column = "SYMBOL",
                                keytype = "ENTREZID", multiVals = "first")
bg$SYMBOL <- unname(known[bg$ENTREZID])
save_csv(bg, "background_genes.csv")
meta <- do.call(rbind, lapply(runs, "[[", "meta"))
save_csv(meta, "summary.csv")
results <- do.call(rbind, lapply(runs, "[[", "terms"))
results <- results[order(results$Analysis, results$Group, results$Background,
                         results$Ontology, results$pvalue, results$ID), ]
gz <- gzfile(file.path(out, "all_tests.csv.gz"), open = "wt", encoding = "UTF-8")
write.csv(results, gz, row.names = FALSE, na = "")
close(gz)
save_csv(results[results$p.adjust < .05, ], "significant_terms.csv")

# taken from: https://orlanc.github.io/cp_enrichment/R_enrichment/kegg_pathway_enrichment.html
read_kegg <- function(path) {
  # load KEGG kos from reference df
  df <- read.delim2(
    path,
    header = TRUE # assumes colnames are present
  )
  # assumes "gene" and "KEGG_ko"
  stopifnot(all(c("gene", "KEGG_ko") %in% colnames(df)))

  # subset
  KEGG_db <- df[, c("gene", "KEGG_ko")]
  colnames(KEGG_db) <- c("id", "ko")

  # flatten
  KEGGpath <-
    stack(
      lapply(split(KEGG_db$ko, KEGG_db$id), function(x) {
        gsub("ko:", "", strsplit(x, ",")[[1]])
      })
    )[, c(2, 1)]
  colnames(KEGGpath) <- c("ID", "KEGG")

  # Delete those IDs that have non-Knumber associated
  KEGGpath <- KEGGpath[KEGGpath$KEGG != "-", ]

  return(KEGGpath)
}

run_kegg <- function(genes, KEGGpath) {
  require("clusterProfiler")
  require("R.utils")
  R.utils::setOption("clusterProfiler.download.method", "auto")

  # subset
  ko_i <- KEGGpath[which(KEGGpath$ID %in% genes), ]$KEGG

  # enrichment
  y <- enrichKEGG(
    ko_i,
    organism = "ko",
    minGSSize = 1,
    keyType = "kegg",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 1
  )

  return(y)
}

plot_kegg <- function(enrichment, title) {
  require(clusterProfiler)
  require("ggplot2")
  require("enrichplot")
  require("RColorBrewer")

  p <- clusterProfiler::dotplot(enrichment) + ggtitle(title)
  return(p)
}

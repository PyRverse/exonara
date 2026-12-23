# Usage: Rscript --vanilla reference/fold_changes/expression.R DATA_DIR NAME OUTPUT.csv
#
# The fitted expression that plotDEXSeq draws, by condition, from DEXSeq's own code with
# converged fits (see fit.R).
suppressPackageStartupMessages(library(DEXSeq))
args <- commandArgs(TRUE)
samples <- read.csv(file.path(args[1], paste0(args[2], "-samples.csv")), row.names = 1,
                    stringsAsFactors = TRUE)
table <- read.csv(file.path(args[1], paste0(args[2], "-counts.csv")), check.names = FALSE,
                  colClasses = c(gene = "character", feature = "character"))
counts <- as.matrix(table[, rownames(samples)])
storage.mode(counts) <- "integer"
dxd <- DEXSeqDataSet(counts, samples, ~ sample + exon + condition:exon, table$feature, table$gene)
dxr <- suppressWarnings(DEXSeq(dxd))
original <- deparse(DEXSeq:::fitAndArrangeCoefs)
stopifnot(sum(grepl("tol = 0.01", original)) == 1)
converged <- eval(parse(text = sub("tol = 0.01", "tol = 1e-12, maxit = 200", original)))
environment(converged) <- asNamespace("DEXSeq")
assignInNamespace("fitAndArrangeCoefs", converged, "DEXSeq")
rows <- suppressMessages(lapply(unique(table$gene), function(gene) {
  effects <- DEXSeq:::getEffectsForGene(gene, dxr, 2400, "condition")
  if (!is.null(effects)) signif(exp(effects$expression), 13)
}))
result <- do.call(rbind, rows)
result <- data.frame(bin = rownames(result), result)
write.csv(result, args[3], row.names = FALSE, quote = FALSE)

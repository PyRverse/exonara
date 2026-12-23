# Usage: Rscript --vanilla reference/simulation/reorder.R DIR NEW_FILE.csv SEED...
#
# DIR holds the output of generate.R. Repeats DEXSeq for each seed with the samples in
# another order and counts the final dispersions that move by more than the budget. Four
# samples have 8 distinct orderings; for six samples 20 random ones are drawn.
suppressPackageStartupMessages(library(DEXSeq))
stopifnot(getRversion() == "4.6.1", packageVersion("DEXSeq") == "1.58.0",
          packageVersion("DESeq2") == "1.52.0")
args <- commandArgs(TRUE)
stopifnot(length(args) >= 3, !file.exists(args[2]))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(91010)

final <- function(table, order) {
  n <- length(order)
  y <- as.matrix(table[paste0("s", 1:n)])[, order]
  colnames(y) <- paste0("s", 1:n)
  sample <- data.frame(condition = factor(rep(0:1, each = n / 2)[order]), row.names = colnames(y))
  d <- DEXSeqDataSet(y, sample, ~ sample + exon + condition:exon, table$id, table$gene)
  d <- estimateSizeFactors(d)
  if (n == 4) {
    x <- DEXSeq:::rmDepCols(model.matrix(design(d), as.data.frame(colData(d))))
    d <- DESeq2::estimateDispersionsGeneEst(d, modelMatrix = x, niter = 10, quiet = TRUE)
    d <- DESeq2::estimateDispersionsFit(d, fitType = "mean", quiet = TRUE)
    d <- DESeq2::estimateDispersionsMAP(d, modelMatrix = x, dispPriorVar = .25, quiet = TRUE)
  } else d <- estimateDispersions(d, fitType = "mean", quiet = TRUE)
  dispersions(d)
}

rows <- list()
for (seed in args[-(1:2)]) {
  table <- read.csv(file.path(args[1], paste0(seed, ".csv")))
  n <- sum(grepl("^s[0-9]$", names(table)))
  orders <- if (n == 4) {
    list(1:4, c(2, 1, 3, 4), c(1, 2, 4, 3), c(2, 1, 4, 3),
         c(3, 4, 1, 2), c(4, 3, 1, 2), c(3, 4, 2, 1), c(4, 3, 2, 1))
  } else c(list(1:6), replicate(20, sample(6), simplify = FALSE))
  for (order in orders) {
    value <- suppressWarnings(suppressMessages(final(table, order)))
    off <- abs(value - table$final)
    rows[[length(rows) + 1]] <- data.frame(
      seed, order = paste(order, collapse = " "),
      outside = sum(off > 1e-6 + 1e-4 * table$final), largest = signif(max(off), 4))
  }
}
write.csv(do.call(rbind, rows), args[2], row.names = FALSE, quote = FALSE)

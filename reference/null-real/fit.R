# Usage: Rscript --vanilla reference/null-real/fit.R COUNTS.csv SPLITS_DIR SIZE FIRST LAST OUTPUT.csv
#
# DEXSeq with its defaults on the random splits that run.py wrote.
suppressPackageStartupMessages(library(DEXSeq))
args <- commandArgs(TRUE)
table <- read.csv(args[1], colClasses = c(gene = "character", feature = "character"))
size <- as.integer(args[3])
rows <- lapply(seq(as.integer(args[4]), as.integer(args[5])), function(number) {
  samples <- read.csv(file.path(args[2], sprintf("%d-%03d.csv", size, number)), row.names = 1,
                      stringsAsFactors = TRUE)
  counts <- as.matrix(table[, rownames(samples)])
  storage.mode(counts) <- "integer"
  suppressWarnings(suppressMessages({
    d <- DEXSeqDataSet(counts, samples, ~ sample + exon + condition:exon, table$feature,
                       table$gene)
    d <- testForDEU(estimateDispersions(estimateSizeFactors(d), quiet = TRUE))
    r <- DEXSeqResults(d)
    q <- perGeneQValue(r)
  }))
  called <- function(level) rownames(r)[which(r$padj < level)]
  data.frame(size = size, split = number, setting = "DEXSeq",
             trend = attr(dispersionFunction(d), "fitType"), tested = sum(!is.na(r$pvalue)),
             p_below_05 = sum(r$pvalue < 0.05, na.rm = TRUE),
             calls_05 = length(called(0.05)), calls_10 = length(called(0.1)),
             genes_05 = sum(q < 0.05), genes_10 = sum(q < 0.1),
             bins_05 = paste(called(0.05), collapse = " "),
             bins_10 = paste(called(0.1), collapse = " "))
})
write.csv(do.call(rbind, rows), args[6], row.names = FALSE, quote = FALSE)

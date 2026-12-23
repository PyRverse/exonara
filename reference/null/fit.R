# Usage: Rscript --vanilla reference/null/fit.R DATA_DIRECTORY OUTPUT.csv
#
# DEXSeq with its defaults on the data sets that simulate.py wrote.
suppressPackageStartupMessages(library(DEXSeq))
args <- commandArgs(TRUE)
rows <- lapply(sort(list.files(args[1], pattern = "\\.csv$")), function(file) {
  table <- read.csv(file.path(args[1], file), row.names = 1)
  part <- strsplit(rownames(table), ":")
  size <- ncol(table) / 2
  samples <- data.frame(condition = factor(rep(c("control", "treated"), each = size)),
                        row.names = names(table))
  id <- as.integer(strsplit(sub("\\.csv", "", file), "-")[[1]])
  tryCatch(suppressWarnings(suppressMessages({
    d <- DEXSeqDataSet(as.matrix(table), samples, ~ sample + exon + condition:exon,
                       vapply(part, `[`, "", 2), vapply(part, `[`, "", 1))
    d <- testForDEU(estimateDispersions(estimateSizeFactors(d), quiet = TRUE))
    r <- DEXSeqResults(d)
    q <- perGeneQValue(r)
    called <- function(level) paste(rownames(r)[which(r$padj < level)], collapse = " ")
    data.frame(size = id[1], set = id[2], error = "",
               trend = attr(dispersionFunction(d), "fitType"), tested = sum(!is.na(r$pvalue)),
               p_below_05 = sum(r$pvalue < 0.05, na.rm = TRUE), calls_05 = called(0.05),
               calls_10 = called(0.1), genes_05 = sum(q < 0.05), genes_10 = sum(q < 0.1))
  })), error = function(e) data.frame(
    size = id[1], set = id[2], error = gsub("[,\n]", " ", conditionMessage(e)), trend = NA,
    tested = NA, p_below_05 = NA, calls_05 = NA, calls_10 = NA, genes_05 = NA, genes_10 = NA))
})
write.csv(do.call(rbind, rows), args[2], row.names = FALSE, quote = FALSE)

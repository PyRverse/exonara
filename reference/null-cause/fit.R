# Usage: Rscript --vanilla reference/null-cause/fit.R COUNTS.csv SPLITS_DIR SIZE FIRST LAST OUTPUT.csv [BINS76.csv]
#
# DEXSeq 1.58.0 on the splits of write_splits.py: the defaults, the trend as a floor for the
# dispersion and, with BINS76.csv, the raw 76-sample dispersion of each bin (oracle). A split
# where DEXSeq stops with an error gets one row with the message.
suppressPackageStartupMessages(library(DEXSeq))
args <- commandArgs(TRUE)
table <- read.csv(args[1], colClasses = c(gene = "character", feature = "character"))
size <- as.integer(args[3])
oracle <- NULL
if (length(args) > 6) {
  bins <- read.csv(args[7], row.names = 1)
  oracle <- bins[paste0(table$gene, ":", table$feature), "dispersion_raw"]
  oracle <- pmin(pmax(ifelse(is.na(oracle), 1, oracle), 1e-8), 10)
}
test <- function(d, values = NULL) {
  if (!is.null(values)) {
    mcols(d)$dispersion <- values
  }
  d <- testForDEU(d)
  r <- DEXSeqResults(d)
  list(r = r, q = perGeneQValue(r))
}
rows <- list()
for (number in seq(as.integer(args[4]), as.integer(args[5]))) {
  samples <- read.csv(file.path(args[2], sprintf("%d-%03d.csv", size, number)), row.names = 1,
                      stringsAsFactors = TRUE)
  counts <- as.matrix(table[, rownames(samples)])
  storage.mode(counts) <- "integer"
  runs <- tryCatch(suppressWarnings(suppressMessages({
    d <- DEXSeqDataSet(counts, samples, ~ sample + exon + condition:exon, table$feature,
                       table$gene)
    d <- estimateDispersions(estimateSizeFactors(d), quiet = TRUE)
    fitted <- dispersionFunction(d)(mcols(d)$exonBaseMean)
    runs <- list(DEXSeq = test(d),
                 "DEXSeq, trend as floor" = test(d, pmax(mcols(d)$dispersion, fitted)))
    if (!is.null(oracle)) runs[["DEXSeq, oracle dispersion"]] <- test(d, oracle)
    runs
  })), error = function(e) conditionMessage(e))
  if (is.character(runs)) {
    rows[[length(rows) + 1]] <- data.frame(
      size = size, split = number, setting = "DEXSeq", tested = NA, p_below_05 = NA,
      p_below_1e3 = NA, p_below_1e4 = NA, p_below_1e5 = NA, calls_05 = NA, calls_10 = NA,
      genes_05 = NA, bins_05 = "", error = runs)
    next
  }
  for (setting in names(runs)) {
    r <- runs[[setting]]$r
    called <- rownames(r)[which(r$padj < 0.05)]
    rows[[length(rows) + 1]] <- data.frame(
      size = size, split = number, setting = setting, tested = sum(!is.na(r$pvalue)),
      p_below_05 = sum(r$pvalue < 0.05, na.rm = TRUE),
      p_below_1e3 = sum(r$pvalue < 1e-3, na.rm = TRUE),
      p_below_1e4 = sum(r$pvalue < 1e-4, na.rm = TRUE),
      p_below_1e5 = sum(r$pvalue < 1e-5, na.rm = TRUE),
      calls_05 = length(called), calls_10 = sum(r$padj < 0.1, na.rm = TRUE),
      genes_05 = sum(runs[[setting]]$q < 0.05), bins_05 = paste(called, collapse = " "),
      error = NA)
  }
}
write.csv(do.call(rbind, rows), args[6], row.names = FALSE)

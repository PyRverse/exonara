# Usage: Rscript --vanilla reference/core/fallback.R NEW_FILE.csv
#
# Two-bin genes with many missing samples, for which DESeq2's usual fitting often does not
# converge and its second optimizer is used. Dispersions are given, size factors are one.
suppressPackageStartupMessages(library(DEXSeq))
out <- commandArgs(TRUE)[1]
stopifnot(!is.na(out), !file.exists(out))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(91008)
genes <- 3000
level <- exp(rnorm(2 * genes, 1.5, 2.5))
dispersion <- signif(exp(runif(genes, log(1e-6), log(5))), 6)
gene <- rep(seq_len(genes), each = 2)
present <- matrix(runif(12 * genes) > 0.3, 2 * genes)
mean <- level * exp(matrix(rnorm(12 * genes, 0, 0.5), 2 * genes)) * present
counts <- matrix(rnbinom(12 * genes, mu = mean, size = 1 / pmax(dispersion[gene], 0.01)), 2 * genes)
colnames(counts) <- paste0("s", 1:6)
samples <- data.frame(row.names = colnames(counts), condition = rep(c("a", "b"), each = 3))
feature <- rep(c("E1", "E2"), genes)
suppressWarnings(suppressMessages({
  d <- DEXSeqDataSet(counts, samples, ~ sample + exon + condition:exon, feature,
                     sprintf("g%04d", gene))
  sizeFactors(d) <- rep(1, 12)
  dispersions(d) <- dispersion[gene]
  mcols(d)$allZero <- rowSums(counts(d)[, 1:6]) == 0 | rowSums(counts(d)[, 7:12]) == 0
  d <- testForDEU(d)
}))
m <- mcols(d)
table <- data.frame(gene = sprintf("g%04d", gene), feature, counts, dispersion = dispersion[gene],
                    stat = signif(m$LRTStatistic, 13), pvalue = signif(m$LRTPvalue, 13),
                    iterations = m$betaIter, full_converged = m$fullBetaConv,
                    reduced_converged = m$reducedBetaConv)
# Keep the genes that need the second optimizer in the full model, and as many others.
slow <- unique(table$gene[which(table$iterations >= 100)])
other <- setdiff(table$gene, slow)
write.csv(table[table$gene %in% c(slow, head(other, max(20, length(slow)))), ], out,
          row.names = FALSE, quote = FALSE)
cat(length(slow), "genes with a bin that needs the second optimizer\n")

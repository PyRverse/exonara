# Usage: Rscript --vanilla reference/core/prior_tables.R OUTPUT.csv
#
# Histograms that DESeq2::estimateDispersionsPriorVar simulates for designs with one to
# three residual degrees of freedom. It always starts from seed 2 and the draws do not
# depend on the data, so Exonara stores the counts instead of R's random numbers.
# Adapted from DESeq2 1.52.0 R/core.R (LGPL >= 3), see NOTICE.
out <- commandArgs(TRUE)[1]
stopifnot(!is.na(out), !file.exists(out))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
breaks <- -20:20 / 2
variances <- seq(from = 0, to = 8, length = 200)
tables <- lapply(1:3, function(df) {
  set.seed(2)
  t(sapply(variances, function(x) {
    draws <- log(rchisq(1e4, df = df)) + rnorm(1e4, 0, sqrt(x)) - log(df)
    draws <- draws[draws > min(breaks) & draws < max(breaks)]
    c(df, x, hist(draws, breaks = breaks, plot = FALSE)$counts)
  }))
})
table <- as.data.frame(do.call(rbind, tables))
names(table) <- c("residual_df", "variance", sprintf("from_%g", breaks[-41]))
table$variance <- signif(table$variance, 6)
write.csv(table, out, row.names = FALSE, quote = FALSE)

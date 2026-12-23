# Usage: Rscript --vanilla reference/fold_changes/large_gene.R NEW_DIRECTORY
#
# Synthetic 3 against 3 counts with one gene of 450 bins, for docs/output-protocol.md.
out <- commandArgs(TRUE)[1]
stopifnot(!is.na(out), !file.exists(out))
dir.create(out)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(91011)
samples <- data.frame(sample = sprintf("s%d", 1:6), condition = rep(c("control", "treated"), each = 3))
depth <- c(0.8, 1.1, 1.3, 0.9, 1.2, 0.7)
last <- samples$condition == "treated"
rows <- lapply(1:61, function(g) {
  size <- if (g == 1) 450 else sample(2:9, 1)
  mean <- outer(exp(rnorm(1, 5, 0.7) + rnorm(size, 0, 0.6)), depth)
  if (g %% 2) mean[, last] <- mean[, last] * 1.8
  if (g == 1) mean[1:20, last] <- mean[1:20, last] / 3
  if (g %% 8 == 0) mean[1, last] <- mean[1, last] * 4
  dispersion <- (0.03 + 1.5 / rowMeans(mean)) * exp(rnorm(size, 0, 0.5))
  counts <- matrix(rnbinom(size * 6, mu = mean, size = 1 / dispersion), size)
  data.frame(gene = sprintf("g%03d", g), feature = sprintf("E%03d", seq_len(size)), counts)
})
table <- do.call(rbind, rows)
names(table)[-(1:2)] <- samples$sample
write.csv(samples, file.path(out, "large-gene-samples.csv"), row.names = FALSE, quote = FALSE)
write.csv(table, file.path(out, "large-gene-counts.csv"), row.names = FALSE, quote = FALSE)

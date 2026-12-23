# Usage: Rscript --vanilla reference/core/data.R NEW_DIRECTORY
#
# Synthetic counts for the designs in docs/core-protocol.md. No real data are used.
out <- commandArgs(TRUE)[1]
stopifnot(!is.na(out), !file.exists(out))
dir.create(out)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

# Genes have 2 to 9 bins. Dispersion falls with the mean and varies between bins.
# One gene in eight changes the use of one bin in the last group, by a factor of four
# or, in every third such gene, completely. Expression of every other gene changes too.
simulate <- function(seed, samples, genes, centre, spread, asymptotic = 0.03, extra = 1.5) {
  set.seed(seed)
  n <- nrow(samples)
  depth <- exp(seq(-0.35, 0.35, length.out = n))[sample(n)]
  groups <- unique(samples$condition)
  last <- samples$condition == groups[length(groups)]
  rows <- lapply(seq_len(genes), function(g) {
    size <- sample(2:9, 1)
    level <- rnorm(1, centre, spread)
    usage <- exp(rnorm(size, 0, 1))
    mean <- outer(exp(level) * usage, depth)
    if (g %% 2 == 0) mean[, last] <- mean[, last] * 1.8
    if (g %% 8 == 1) {
      strong <- which.max(usage)
      mean[strong, last] <- if (g %% 24 == 1) 0 else mean[strong, last] / 4
    }
    if ("batch" %in% names(samples) && g %% 5 == 0) {
      later <- samples$batch == "b"
      mean[1, later] <- mean[1, later] * 2.5
    }
    if ("age" %in% names(samples) && g %% 5 == 0) {
      mean[1, ] <- mean[1, ] * exp((samples$age - 50) / 15)
    }
    noise <- exp(rnorm(size, 0, 0.5))
    dispersion <- (asymptotic + extra / pmax(rowMeans(mean), 0.1)) * noise
    counts <- matrix(rnbinom(size * n, mu = mean, size = 1 / dispersion), size)
    data.frame(gene = sprintf("g%03d", g), feature = sprintf("E%03d", seq_len(size)), counts)
  })
  table <- do.call(rbind, rows)
  names(table)[-(1:2)] <- samples$sample
  table
}

design <- function(condition, ...) {
  data.frame(sample = sprintf("s%d", seq_along(condition)), condition = condition, ...)
}
save <- function(name, samples, counts) {
  write.csv(samples, file.path(out, paste0(name, "-samples.csv")), row.names = FALSE, quote = FALSE)
  write.csv(counts, file.path(out, paste0(name, "-counts.csv")), row.names = FALSE, quote = FALSE)
}

two <- design(rep(c("control", "treated"), c(4, 3)))
save("two-group", two, simulate(91001, two, 110, 4.5, 1.3))
blocked <- design(rep(c("control", "treated"), each = 4), batch = rep(c("a", "b"), 4))
save("blocked", blocked, simulate(91002, blocked, 100, 4.5, 1.3))
small <- design(rep(c("control", "treated"), each = 2))
save("two-by-two", small, simulate(91003, small, 110, 4.5, 1.3))
uneven <- design(rep(c("control", "treated"), c(2, 3)))
save("two-by-three", uneven, simulate(91004, uneven, 110, 4.5, 1.3))
three <- design(rep(c("control", "low", "high"), each = 3))
save("three-group", three, simulate(91005, three, 100, 4.5, 1.3))
numeric <- design(rep(c("control", "treated"), each = 4), age = c(31, 44, 58, 67, 35, 49, 52, 71))
save("numeric", numeric, simulate(91006, numeric, 100, 4.5, 1.3))
# Ages far from zero with little spread. fit.R scales them, as Exonara does.
narrow <- design(rep(c("control", "treated"), each = 4), age = c(58, 61, 63, 64, 59, 60, 62, 64))
save("narrow-age", narrow, simulate(91009, narrow, 80, 4.5, 1.3))
# Transcripts of 3 against 3 samples with only rows without any read removed.
sparse <- design(rep(c("female", "male"), each = 3))
counts <- simulate(91007, sparse, 170, 1.6, 1.9, asymptotic = 0.3, extra = 2)
save("sparse", sparse, counts[rowSums(counts[, -(1:2)]) > 0, ])

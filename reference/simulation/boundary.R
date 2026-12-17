# SPDX-License-Identifier: GPL-3.0-or-later
# Deterministic DEXSeq reference on both sides of the residual-df threshold.
# Usage: Rscript --vanilla reference/simulation/boundary.R NEW_OUTPUT_DIR
# Seed 86501 was fixed before the first run. Six samples (three per group,
# residual df 4) use the DEXSeq wrapper and its estimated prior variance.
# Dropping the last treated sample leaves three versus two (residual df 3),
# which needs the supplied prior variance 0.25 in both implementations.
suppressPackageStartupMessages(library(DEXSeq))
stopifnot(getRversion() == "4.6.1", packageVersion("DEXSeq") == "1.58.0",
          packageVersion("DESeq2") == "1.52.0")
set.seed(86501)
group <- c(0, 0, 0, 1, 1, 1)
# Library sizes vary within each group and are not ordered by condition.
library_size <- c(1.35, 0.6, 1.0, 0.75, 1.5, 0.9)
genes <- rep(sprintf("g%02d", 1:24), each = 3)
mu <- outer(runif(72, 80, 300), library_size)
mu[c(1, 4, 7, 10), group == 1] <- 5 * mu[c(1, 4, 7, 10), group == 1]
mu[13:24, group == 1] <- 2 * mu[13:24, group == 1]
y <- matrix(rnbinom(length(mu), mu = mu, size = 1 / c(.05, .15, .3)), 72,
            dimnames = list(sprintf("e%02d", 1:72), paste0("s", 1:6)))
y[72, ] <- c(10, 4000, 10, 4000, 10, 4000)

fit <- function(keep) {
    sample <- data.frame(condition = factor(group[keep]), row.names = colnames(y)[keep])
    d <- DEXSeqDataSet(y[, keep], sample, design = ~sample + exon + condition:exon,
                       featureID = rownames(y), groupID = genes)
    d <- estimateSizeFactors(d)
    x <- DEXSeq:::rmDepCols(model.matrix(design(d), as.data.frame(colData(d))))
    df <- nrow(x) - qr(x)$rank
    if (df >= 4) {
        d <- estimateDispersions(d, fitType = "mean", quiet = TRUE)
        prior <- DESeq2:::estimateDispersionsPriorVar(d, modelMatrix = x)
    } else {
        prior <- .25
        d <- DESeq2::estimateDispersionsGeneEst(d, modelMatrix = x, niter = 10, quiet = TRUE)
        d <- DESeq2::estimateDispersionsFit(d, fitType = "mean", quiet = TRUE)
        d <- DESeq2::estimateDispersionsMAP(d, modelMatrix = x, dispPriorVar = prior,
                                            quiet = TRUE)
    }
    meta <- mcols(d)
    d <- testForDEU(d)
    res <- results(d, independentFiltering = FALSE, cooksCutoff = FALSE)
    stopifnot(all(meta$featureID == rownames(y)), all(mcols(d)$featureID == rownames(y)))
    out <- data.frame(id = rownames(y), gene = genes, y[, keep], residual_df = df,
                      prior_variance = prior, raw = meta$dispGeneEst,
                      raw_iterations = meta$dispGeneIter, trend = meta$dispFit,
                      final = dispersions(d), map_iterations = meta$dispIter,
                      outlier = meta$dispOutlier, stat = res$stat, pvalue = res$pvalue,
                      bh = res$padj, full_converged = mcols(d)$fullBetaConv,
                      reduced_converged = mcols(d)$reducedBetaConv,
                      size_factor = rep(sizeFactors(d)[seq_along(keep)], length.out = 72))
    out[] <- lapply(out, function(v) if (is.double(v)) sprintf("%.17g", v) else v)
    out
}
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1]))
dir.create(args[1], recursive = TRUE)
for (keep in list(1:6, 1:5)) {
    result <- fit(keep)
    name <- sprintf("boundary-df%d.csv", result$residual_df[1])
    write.csv(result, file.path(args[1], name), row.names = FALSE, quote = FALSE)
}
session <- sub(" +$", "", capture.output(sessionInfo()))
# Keep library file names but drop machine-specific directories.
session <- gsub("/[^ ;]*/", "", session)
writeLines(session, file.path(args[1], "boundary-session.txt"))

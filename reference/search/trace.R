# SPDX-License-Identifier: GPL-3.0-or-later
# Record every DESeq2 dispersion search for archived count tables.
# Usage: Rscript --vanilla reference/search/trace.R NEW_OUTPUT_DIR TABLE.csv [TABLE.csv ...]
# Each table has id, gene and s1..sn columns as written by reference/simulation, or
# feature_id, gene_id and four samples as written by reference/check_pasilla.py.
# The statistical calls are those of the archived generators. Only the arguments and
# return value of DESeq2:::fitDispWrapper are observed.
suppressPackageStartupMessages(library(DEXSeq))
stopifnot(getRversion() == "4.6.1", packageVersion("DEXSeq") == "1.58.0",
          packageVersion("DESeq2") == "1.52.0")
args <- commandArgs(TRUE)
stopifnot(length(args) >= 2L, !file.exists(args[1]))
dir.create(args[1], recursive = TRUE)

ns <- asNamespace("DESeq2")
original <- get("fitDispWrapper", ns)
log <- new.env()
observer <- function() {
    a <- mget(names(formals(original)), environment())
    start <- a$log_alphaSEXP + 0  # the native routine may reuse this vector
    fit <- do.call(original, a)
    log$searches[[length(log$searches) + 1L]] <- data.frame(
        id = rownames(a$ySEXP), stage = if (a$usePriorSEXP) "map" else "raw",
        round = length(log$searches) + 1L, start = start, first_score = c(fit$initial_dlp),
        iterations = c(fit$iter), accepted = c(fit$iter_accept),
        last_change = c(fit$last_change), end = c(fit$log_alpha))
    fit
}
formals(observer) <- formals(original)  # the original reads its own argument names
unlockBinding("fitDispWrapper", ns)
assign("fitDispWrapper", observer, envir = ns)

encode <- function(table) {
    table[] <- lapply(table, function(v) if (is.double(v)) sprintf("%.17g", v) else v)
    table
}
for (path in args[-1]) {
    frame <- read.csv(path, check.names = FALSE)
    if ("feature_id" %in% names(frame)) {
        ids <- frame$feature_id
        genes <- frame$gene_id
        y <- as.matrix(frame[, -(1:2)])
        features <- sub("^[^:]*:", "", ids)
    } else {
        ids <- paste0(frame$gene, ":", frame$id)
        genes <- frame$gene
        y <- as.matrix(frame[, grep("^s[0-9]+$", names(frame))])
        features <- frame$id
    }
    n <- ncol(y)
    group <- if (n == 5L) c(0, 0, 0, 1, 1) else rep(0:1, each = n / 2)
    storage.mode(y) <- "integer"
    rownames(y) <- ids
    sample <- data.frame(condition = factor(group), row.names = colnames(y))
    log$searches <- list()
    d <- suppressWarnings(suppressMessages(DEXSeqDataSet(
        y, sample, design = ~sample + exon + condition:exon,
        featureID = features, groupID = genes)))
    d <- estimateSizeFactors(d)
    x <- DEXSeq:::rmDepCols(model.matrix(design(d), as.data.frame(colData(d))))
    if (n == 6L) {
        d <- estimateDispersions(d, fitType = "mean", quiet = TRUE)
        prior <- DESeq2:::estimateDispersionsPriorVar(d, modelMatrix = x)
    } else {
        prior <- 0.25
        d <- DESeq2::estimateDispersionsGeneEst(d, modelMatrix = x, niter = 10, quiet = TRUE)
        d <- DESeq2::estimateDispersionsFit(d, fitType = "mean", quiet = TRUE)
        d <- DESeq2::estimateDispersionsMAP(d, modelMatrix = x, dispPriorVar = prior,
                                            quiet = TRUE)
    }
    meta <- mcols(d)
    stopifnot(identical(rownames(d), as.character(ids)))
    res <- results(suppressMessages(testForDEU(d)), independentFiltering = FALSE,
                   cooksCutoff = FALSE)
    name <- sub("\\.csv$", "", basename(path))
    write.csv(encode(do.call(rbind, log$searches)),
              file.path(args[1], paste0(name, "-searches.csv")), row.names = FALSE,
              quote = FALSE)
    write.csv(encode(data.frame(
        id = ids, raw = meta$dispGeneEst, raw_iterations = meta$dispGeneIter,
        trend = meta$dispFit, final = dispersions(d), map_iterations = meta$dispIter,
        outlier = meta$dispOutlier, prior_variance = prior, bh = res$padj)),
        file.path(args[1], paste0(name, "-bins.csv")), row.names = FALSE, quote = FALSE)
    cat(name, "\n")
}

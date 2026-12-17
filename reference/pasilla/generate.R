# SPDX-License-Identifier: GPL-3.0-or-later
# Run DEXSeq on the prepared Pasilla bins for the fixed and estimated arms.
# Usage: Rscript --vanilla reference/pasilla/generate.R INPUT_DIR NEW_OUTPUT_DIR
# INPUT_DIR holds counts.csv and samples.csv written by reference/check_pasilla.py.
suppressPackageStartupMessages({
    library(DEXSeq)
    library(jsonlite)
})
stopifnot(getRversion() == "4.6.1", packageVersion("DEXSeq") == "1.58.0",
          packageVersion("DESeq2") == "1.52.0")
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2]))
input <- args[1]
output <- args[2]
dir.create(output, recursive = TRUE)
files <- file.path(input, c("counts.csv", "samples.csv"))
frame <- read.csv(files[1], check.names = FALSE,
                  colClasses = c(feature_id = "character", gene_id = "character"))
samples <- read.csv(files[2], colClasses = c(sample_id = "character"))
stopifnot(identical(colnames(frame)[-(1:2)], samples$sample_id),
          !anyDuplicated(frame$feature_id),
          identical(samples$condition, c(0L, 0L, 1L, 1L)))
y <- as.matrix(frame[, samples$sample_id])
stopifnot(all(y == round(y)), all(y >= 0), all(y <= .Machine$integer.max))
storage.mode(y) <- "integer"
rownames(y) <- frame$feature_id
bins <- sub("^[^:]*:", "", frame$feature_id)
stopifnot(identical(paste0(frame$gene_id, ":", bins), frame$feature_id))
coldata <- data.frame(condition = factor(samples$condition, levels = 0:1),
                      row.names = samples$sample_id)

notes <- list()
record <- function(arm, expr) {
    withCallingHandlers(expr,
        warning = function(w) {
            notes[[length(notes) + 1L]] <<- list(arm = arm, type = "warning",
                                                 text = conditionMessage(w))
            invokeRestart("muffleWarning")
        },
        message = function(m) {
            notes[[length(notes) + 1L]] <<- list(arm = arm, type = "message",
                                                 text = trimws(conditionMessage(m)))
            invokeRestart("muffleMessage")
        })
}
make <- function(arm) record(arm, {
    d <- DEXSeqDataSet(y, coldata, design = ~sample + exon + condition:exon,
                       featureID = bins, groupID = frame$gene_id)
    estimateSizeFactors(d)
})
other <- function(d) colData(d)$exon == "others"
summarize <- function(d, arm) {
    res <- record(arm, results(d, independentFiltering = FALSE, cooksCutoff = FALSE))
    meta <- mcols(d)
    stopifnot(identical(rownames(d), frame$feature_id),
              identical(as.character(meta$featureID), bins),
              identical(as.character(meta$groupID), frame$gene_id),
              identical(rownames(res), frame$feature_id))
    mu <- assays(d)[["mu"]]
    data.frame(feature_id = frame$feature_id, gene_id = frame$gene_id,
               dispersion = dispersions(d), stat = res$stat, pvalue = res$pvalue,
               padj = res$padj, full_converged = meta$fullBetaConv,
               reduced_converged = meta$reducedBetaConv,
               min_fitted_mean = apply(mu, 1, min),
               exon_or_others_zero = rowSums(featureCounts(d)) == 0 |
                   rowSums(counts(d)[, other(d)]) == 0,
               all_zero = meta$allZero)
}

# Fixed arm: known dispersion 0.2, as in reference/generate.R.
fixed <- make("fixed")
fixed <- DESeq2:::getBaseMeansAndVariances(fixed)
mcols(fixed)$allZero <- rowSums(featureCounts(fixed)) == 0 |
    rowSums(counts(fixed)[, other(fixed)]) == 0
dispersions(fixed) <- rep(0.2, nrow(fixed))
fixed <- record("fixed", testForDEU(fixed))
fixed_table <- summarize(fixed, "fixed")

# Estimated arm: frozen supplied-prior sequence from docs/pasilla-protocol.md.
d <- make("estimated")
x <- DEXSeq:::rmDepCols(model.matrix(design(d), as.data.frame(colData(d))))
d <- record("estimated", {
    d <- DESeq2::estimateDispersionsGeneEst(d, modelMatrix = x, niter = 10, quiet = TRUE)
    d <- DESeq2::estimateDispersionsFit(d, fitType = "mean", quiet = TRUE)
    DESeq2::estimateDispersionsMAP(d, modelMatrix = x, dispPriorVar = 0.25, quiet = TRUE)
})
dispersion_meta <- mcols(d)
d <- record("estimated", testForDEU(d))
estimated <- summarize(d, "estimated")
estimated <- data.frame(estimated[, 1:2], raw = dispersion_meta$dispGeneEst,
                        raw_iterations = dispersion_meta$dispGeneIter,
                        trend = dispersion_meta$dispFit,
                        map_iterations = dispersion_meta$dispIter,
                        outlier = dispersion_meta$dispOutlier, estimated[, -(1:2)])
stopifnot(identical(estimated$dispersion, dispersion_meta$dispersion))

size_factors <- data.frame(sample_id = samples$sample_id,
                           size_factor = unname(sizeFactors(d)[seq_len(nrow(samples))]))
stopifnot(all.equal(size_factors$size_factor,
                    unname(sizeFactors(fixed)[seq_len(nrow(samples))]), tolerance = 0))
save <- function(table, name) {
    # Write doubles with 17 significant digits so the comparison sees binary64 values.
    table[] <- lapply(table, function(v) if (is.double(v)) sprintf("%.17g", v) else v)
    write.csv(table, file.path(output, name), row.names = FALSE, quote = FALSE)
}
save(size_factors, "size_factors.csv")
save(fixed_table, "fixed.csv")
save(estimated, "estimated.csv")
writeLines(sub(" +$", "", capture.output(sessionInfo())), file.path(output, "session-info.txt"))
revision <- function(pkg) {
    desc <- packageDescription(pkg)
    list(version = desc$Version, git_url = desc$git_url, git_branch = desc$git_branch,
         git_last_commit = desc$git_last_commit)
}
metadata <- list(
    generator = "reference/pasilla/generate.R",
    R = as.character(getRversion()),
    platform = R.version$platform,
    packages = lapply(c(DEXSeq = "DEXSeq", DESeq2 = "DESeq2"), revision),
    input_md5 = as.list(setNames(unname(tools::md5sum(files)), basename(files))),
    bins = nrow(y), genes = length(unique(frame$gene_id)), samples = samples$sample_id,
    condition = samples$condition,
    settings = list(design = "~sample + exon + condition:exon",
                    reduced = "~sample + exon", size_factors = "median ratio",
                    fixed_dispersion = 0.2, fit_type = "mean", gene_est_niter = 10,
                    disp_prior_var = 0.25, independent_filtering = FALSE,
                    cooks_cutoff = FALSE, alpha = 0.05,
                    estimated_sequence = c("DESeq2::estimateDispersionsGeneEst",
                                           "DESeq2::estimateDispersionsFit",
                                           "DESeq2::estimateDispersionsMAP")),
    model_matrix = list(columns = colnames(x), rank = qr(x)$rank,
                        residual_df = nrow(x) - qr(x)$rank),
    trend_values = unique(dispersion_meta$dispFit),
    exon_or_others_zero = sum(estimated$exon_or_others_zero),
    final_dispersion_above_8 = sum(estimated$dispersion > 8, na.rm = TRUE),
    maximum_final_dispersion = max(estimated$dispersion, na.rm = TRUE),
    conditions = notes)
write_json(metadata, file.path(output, "metadata.json"), pretty = TRUE,
           auto_unbox = TRUE, digits = NA)

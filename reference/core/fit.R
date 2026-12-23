# Usage: Rscript --vanilla reference/core/fit.R DATA_DIRECTORY NAME NEW_DIRECTORY [ORDERINGS] [scale]
#
# DEXSeq results for one data set of data.R or pasilla.py: once with the defaults and once
# with the mean trend and no independent filtering. With ORDERINGS the samples are also
# reordered that many times and only the movement of R's own results is written. With
# "scale" numeric covariates go through scale(), as DESeq2 advises.
suppressPackageStartupMessages(library(DEXSeq))
args <- commandArgs(TRUE)
scaled <- "scale" %in% args
args <- setdiff(args, "scale")
stopifnot(length(args) >= 3)
folder <- args[1]
name <- args[2]
out <- args[3]
orderings <- if (length(args) > 3) as.integer(args[4]) else 0
dir.create(out, showWarnings = FALSE)

samples <- read.csv(file.path(folder, paste0(name, "-samples.csv")), row.names = 1,
                    stringsAsFactors = FALSE)
table <- read.csv(file.path(folder, paste0(name, "-counts.csv")), check.names = FALSE,
                  colClasses = c(gene = "character", feature = "character"))
covariates <- setdiff(names(samples), "condition")
if (scaled) {
  for (variable in covariates[vapply(samples[covariates], is.numeric, logical(1))]) {
    samples[[variable]] <- as.numeric(scale(samples[[variable]]))
  }
}
exon <- function(variables) if (length(variables)) paste0(variables, ":exon")
full <- reformulate(c("sample", "exon", exon(c(covariates, "condition"))))
reduced <- reformulate(c("sample", "exon", exon(covariates)))

run <- function(order, fit_types) {
  use <- samples[order, , drop = FALSE]
  counts <- as.matrix(table[, rownames(use)])
  storage.mode(counts) <- "integer"
  suppressWarnings(suppressMessages({
    object <- DEXSeqDataSet(counts, use, full, table$feature, table$gene)
    object <- estimateSizeFactors(object)
    lapply(setNames(fit_types, fit_types), function(type) {
      started <- proc.time()
      d <- estimateDispersions(object, fitType = type, formula = full, quiet = TRUE)
      between <- proc.time()
      d <- testForDEU(d, fullModel = full, reducedModel = reduced)
      finished <- proc.time()
      result <- DEXSeqResults(d, independentFiltering = type == "parametric")
      trend <- dispersionFunction(d)
      x <- DEXSeq:::rmDepCols(model.matrix(full, as.data.frame(colData(d))))
      columns <- mcols(d)
      seen <- d
      mcols(seen)$baseMean <- rowMeans(featureCounts(seen, normalized = TRUE))
      list(
        bins = data.frame(
          mean = result$exonBaseMean, raw = columns$dispGeneEst,
          raw_iterations = columns$dispGeneIter, trend = columns$dispFit,
          dispersion = columns$dispersion, outlier = columns$dispOutlier,
          tested = !columns$allZero, full_converged = columns$fullBetaConv,
          reduced_converged = columns$reducedBetaConv, full_iterations = columns$betaIter,
          stat = result$stat, pvalue = result$pvalue, padj = result$padj
        ),
        padj_05 = results(d, alpha = 0.05, filter = result$exonBaseMean)$padj,
        genes = perGeneQValue(result),
        size_factors = sizeFactors(d)[seq_len(nrow(use))],
        fit_type = attr(trend, "fitType"),
        coefficients = c(attr(trend, "coefficients"), attr(trend, "mean")),
        variance = attr(trend, "varLogDispEsts"),
        prior = DESeq2::estimateDispersionsPriorVar(seen, modelMatrix = x),
        threshold = metadata(result)$filterThreshold,
        columns = colnames(x),
        cpu = c(dispersions = sum((between - started)[c(1, 2, 4, 5)]),
                test = sum((finished - between)[c(1, 2, 4, 5)]))
      )
    })
  }))
}

digits <- function(x) if (is.double(x)) signif(x, 13) else x
if (orderings == 0) {
  fits <- run(seq_len(nrow(samples)), c("parametric", "mean"))
  default <- fits$parametric
  mean <- fits$mean
  stopifnot(identical(default$bins$raw, mean$bins$raw))
  bins <- cbind(
    table[, c("gene", "feature")],
    default$bins,
    padj_05 = default$padj_05,
    setNames(mean$bins[, c("trend", "dispersion", "outlier", "stat", "pvalue", "padj")],
             paste0("mean_", c("trend", "dispersion", "outlier", "stat", "pvalue", "padj")))
  )
  bins[] <- lapply(bins, digits)
  write.csv(bins, file.path(out, paste0(name, "-bins.csv")), row.names = FALSE, quote = FALSE)
  genes <- data.frame(gene = names(default$genes), qvalue = digits(as.numeric(default$genes)))
  write.csv(genes, file.path(out, paste0(name, "-genes.csv")), row.names = FALSE, quote = FALSE)
  describe <- function(fit) {
    fit[c("fit_type", "coefficients", "variance", "prior", "threshold", "cpu")] |>
      lapply(as.list)
  }
  meta <- list(
    R = as.character(getRversion()),
    DEXSeq = as.character(packageVersion("DEXSeq")),
    DESeq2 = as.character(packageVersion("DESeq2")),
    scaled = scaled, full = deparse1(full), reduced = deparse1(reduced), columns = default$columns,
    size_factors = as.list(setNames(default$size_factors, rownames(samples))),
    default = describe(default), mean = describe(mean)
  )
  jsonlite::write_json(meta, file.path(out, paste0(name, ".json")), auto_unbox = TRUE,
                       digits = NA, pretty = TRUE)
} else {
  # Every ordering if there are few, otherwise recorded random ones without the original.
  set.seed(20261223)
  n <- nrow(samples)
  chosen <- list()
  while (length(chosen) < min(orderings, factorial(n) - 1)) {
    candidate <- sample(n)
    known <- c(list(seq_len(n)), chosen)
    if (!any(vapply(known, identical, logical(1), candidate))) chosen <- c(chosen, list(candidate))
  }
  base <- run(seq_len(n), "parametric")$parametric
  outside <- function(a, b) {
    d <- abs(a - b)
    sum(d > 1e-6 + 1e-4 * abs(b), na.rm = TRUE)
  }
  largest <- function(a, b) max(abs(a - b), na.rm = TRUE)
  moved <- lapply(chosen, function(order) {
    other <- run(order, "parametric")$parametric
    a <- other$bins
    b <- base$bins
    call <- function(x) !is.na(x$padj) & x$padj < 0.1
    data.frame(
      order = paste(order, collapse = " "),
      raw_outside = outside(a$raw, b$raw), raw_log_ratio = largest(log(a$raw), log(b$raw)),
      final_outside = outside(a$dispersion, b$dispersion),
      final_log_ratio = largest(log(a$dispersion), log(b$dispersion)),
      pvalue = largest(a$pvalue, b$pvalue), padj = largest(a$padj, b$padj),
      missing_differs = sum(is.na(a$padj) != is.na(b$padj)),
      calls = sum(call(a)), calls_differ = sum(call(a) != call(b)),
      gene_qvalue = largest(other$genes[names(base$genes)], base$genes)
    )
  })
  moved <- do.call(rbind, moved)
  moved[] <- lapply(moved, function(x) if (is.double(x)) signif(x, 4) else x)
  write.csv(moved, file.path(out, paste0(name, "-reordered.csv")), row.names = FALSE, quote = FALSE)
}

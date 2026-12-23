# Usage: Rscript --vanilla reference/fold_changes/fit.R DATA_DIR NAME OUT_DIR BY [REFERENCE] [rows=N]
#
# DEXSeq's estimateExonFoldChanges for one data set, by the sample variable BY, run three
# times as docs/output-protocol.md says: as shipped, with converged fits, and converged
# without the bins that have no reads in some group. "rows" is DEXSeq's maxRowsMF.
suppressPackageStartupMessages(library(DEXSeq))
args <- commandArgs(TRUE)
rows <- 2400
given <- grepl("^rows=", args)
if (any(given)) rows <- as.numeric(sub("rows=", "", args[given]))
args <- args[!given]
stopifnot(length(args) >= 4)
folder <- args[1]
name <- args[2]
out <- args[3]
by <- args[4]
reference <- if (length(args) > 4) args[5] else ""

samples <- read.csv(file.path(folder, paste0(name, "-samples.csv")), row.names = 1,
                    stringsAsFactors = TRUE)
table <- read.csv(file.path(folder, paste0(name, "-counts.csv")), check.names = FALSE,
                  colClasses = c(gene = "character", feature = "character"))
covariates <- setdiff(names(samples), "condition")
exon <- function(variables) if (length(variables)) paste0(variables, ":exon")
full <- reformulate(c("sample", "exon", exon(c(covariates, "condition"))))
reduced <- reformulate(c("sample", "exon", exon(covariates)))
counts <- as.matrix(table[, rownames(samples)])
storage.mode(counts) <- "integer"
dxd <- DEXSeqDataSet(counts, samples, full, table$feature, table$gene)
dxd <- estimateDispersions(estimateSizeFactors(dxd), formula = full, quiet = TRUE)
dxd <- testForDEU(dxd, fullModel = full, reducedModel = reduced)

failed <- 0
estimate <- function(object) {
  before <- ncol(mcols(object))
  object <- withCallingHandlers(
    estimateExonFoldChanges(object, fitExpToVar = by, denominator = reference, maxRowsMF = rows),
    message = function(m) {
      if (grepl("^Fit for gene", conditionMessage(m))) failed <<- failed + 1
      invokeRestart("muffleMessage")
    })
  found <- as.data.frame(mcols(object)[, -seq_len(before)])
  folds <- grepl("^log2fold_", names(found))
  names(found)[!folds] <- paste0("usage_", names(found)[!folds])
  found
}
started <- proc.time()
shipped <- estimate(dxd)
seconds <- sum((proc.time() - started)[1:2])
failures <- c(shipped = failed)

original <- deparse(DEXSeq:::fitAndArrangeCoefs)
stopifnot(sum(grepl("tol = 0.01", original)) == 1)
converged_fit <- eval(parse(text = sub("tol = 0.01", "tol = 1e-12, maxit = 200", original)))
environment(converged_fit) <- asNamespace("DEXSeq")
assignInNamespace("fitAndArrangeCoefs", converged_fit, "DEXSeq")
failed <- 0
converged <- estimate(dxd)
failures["converged"] <- failed

group <- samples[[by]]
empty <- Reduce(`|`, lapply(levels(group), function(l) rowSums(counts[, group == l, drop = FALSE]) == 0))
left <- dxd
mcols(left)$allZero <- mcols(left)$allZero | empty
failed <- 0
limit <- estimate(left)
failures["limit"] <- failed

names(converged) <- paste0("converged_", names(converged))
names(limit) <- paste0("limit_", names(limit))
result <- cbind(table[, c("gene", "feature")], dispersion = mcols(dxd)$dispersion,
                shipped, converged, limit)
result[] <- lapply(result, function(x) if (is.double(x)) signif(x, 13) else x)
label <- paste(c(name, by, if (reference != "") reference, if (any(given)) rows), collapse = "-")
write.csv(result, file.path(out, paste0(label, ".csv")), row.names = FALSE, quote = FALSE)
trend <- dispersionFunction(dxd)
jsonlite::write_json(
  list(name = name, by = by, reference = reference, rows = rows, R = as.character(getRversion()),
       DEXSeq = as.character(packageVersion("DEXSeq")),
       statmod = as.character(packageVersion("statmod")),
       trend = as.list(attr(trend, "coefficients")), fit_type = attr(trend, "fitType"),
       size_factors = as.list(sizeFactors(dxd)[seq_len(nrow(samples))]),
       failed_fits = as.list(failures), seconds = round(seconds, 1)),
  file.path(out, paste0(label, ".json")), auto_unbox = TRUE, digits = NA, pretty = TRUE)

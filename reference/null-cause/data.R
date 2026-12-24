# Usage: Rscript --vanilla reference/null-cause/data.R rse_exon.Rdata samples.csv NEW_DIRECTORY
#
# Bin width and chromosome for the tables of reference/null-real/data.R, in the same names,
# and the sex of each sample from XIST and RPS4Y1. Expressed Y genes mean male cells, so
# one sample with much XIST and RPS4Y1 counts as male.
suppressPackageStartupMessages(library(SummarizedExperiment))
args <- commandArgs(TRUE)
load(args[1])
use <- read.csv(args[2])
out <- args[3]
stopifnot(!file.exists(out))
dir.create(out)
ranges <- rowRanges(rse_exon)
gene <- names(ranges)
order <- order(gene, start(ranges), method = "radix")
number <- ave(seq_along(order), gene[order], FUN = seq_along)
bins <- data.frame(bin = sprintf("%s:E%03d", gene[order], number),
                   chromosome = as.character(seqnames(ranges))[order],
                   width = width(ranges)[order])
write.csv(bins, file.path(out, "bins.csv"), row.names = FALSE, quote = FALSE)
counts <- assay(rse_exon)[, match(use$run, colData(rse_exon)$run)] / 79
total <- function(id) colSums(counts[startsWith(gene, id), , drop = FALSE])
xist <- total("ENSG00000229807.")
y <- total("ENSG00000129824.")
share <- y / (y + xist + 1)
sex <- data.frame(sample = use$run, xist = round(xist), rps4y1 = round(y),
                  sex = ifelse(share > 0.2, "male", "female"))
write.csv(sex, file.path(out, "sex.csv"), row.names = FALSE, quote = FALSE)
print(table(sex$sex, useNA = "always"))

# Usage: Rscript --vanilla reference/null-real/data.R rse_exon.Rdata NEW_DIRECTORY
#
# Exon counts of normal skin samples from recount2 (SRP035988, version 2), as
# docs/real-data-protocol.md says. Writes samples.csv, all-counts.csv with every usable gene
# and counts.csv with 1,000 random genes.
suppressPackageStartupMessages(library(SummarizedExperiment))
args <- commandArgs(TRUE)
load(args[1])
out <- args[2]
stopifnot(!file.exists(out))
dir.create(out)
samples <- as.data.frame(colData(rse_exon))
kind <- vapply(samples$characteristics, function(x) paste(unlist(x), collapse = ";"), "")
use <- kind == "tissue type: normal skin" & samples$avg_read_length == 79 &
  samples$mapped_read_count >= 2e7
use <- use & !duplicated(ifelse(use, samples$sample, NA))
ranges <- rowRanges(rse_exon)
gene <- names(ranges)
hits <- findOverlaps(ranges, ignore.strand = TRUE, drop.self = TRUE)
shared <- gene[queryHits(hits)] != gene[subjectHits(hits)]
shared <- unique(gene[queryHits(hits)][shared])
counts <- round(assay(rse_exon)[, use] / 79)
total <- rowsum(rowMeans(counts), gene)[, 1]
bins <- table(gene)[names(total)]
eligible <- setdiff(names(total)[total >= 10 & bins >= 2], shared)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261223)
chosen <- sample(sort(eligible, method = "radix"), 1000)
keep <- gene %in% eligible
# Bins are numbered along the chromosome.
order <- order(gene[keep], start(ranges)[keep], method = "radix")
table <- data.frame(gene = gene[keep], counts[keep, ], check.names = FALSE)[order, ]
number <- ave(seq_along(table$gene), table$gene, FUN = seq_along)
table <- cbind(gene = table$gene, feature = sprintf("E%03d", number), table[, -1])
drawn <- table[table$gene %in% chosen, ]
write.csv(table, file.path(out, "all-counts.csv"), row.names = FALSE, quote = FALSE)
write.csv(drawn, file.path(out, "counts.csv"), row.names = FALSE, quote = FALSE)
write.csv(samples[use, c("run", "sample", "mapped_read_count")],
          file.path(out, "samples.csv"), row.names = FALSE, quote = FALSE)
cat(sum(use), "samples,", length(eligible), "eligible genes,", nrow(table), "bins,",
    nrow(drawn), "drawn bins\n")

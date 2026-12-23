# Usage: Rscript --vanilla reference/real/parathyroid.R parathyroidSE_SOURCE_DIR NEW_DIRECTORY
#
# Writes the exon counts of parathyroidSE (GSE37211) as files: a flattened annotation and
# one count file per culture, in the format of dexseq_count.py. Runs of the same culture are
# added up.
suppressPackageStartupMessages(library(SummarizedExperiment))
args <- commandArgs(TRUE)
load(file.path(args[1], "data", "parathyroidExonsSE.RData"))
out <- args[2]
stopifnot(!file.exists(out))
dir.create(out)
runs <- as.data.frame(colData(parathyroidExonsSE))
runs$name <- paste0("p", runs$patient, "_", runs$treatment, "_", runs$time)
counts <- t(rowsum(t(assay(parathyroidExonsSE)), runs$name))
ranges <- rowRanges(parathyroidExonsSE)
stopifnot(all(lengths(mcols(ranges)$gene_id) == 1))
chrom <- as.character(seqnames(ranges))
strand <- as.character(strand(ranges))
gene <- unlist(mcols(ranges)$gene_id)
number <- sprintf("%03d", mcols(ranges)$exonic_part)
transcripts <- unstrsplit(mcols(ranges)$tx_name, "+")
first <- !duplicated(gene)
low <- vapply(split(start(ranges), gene), min, 0L)
high <- vapply(split(end(ranges), gene), max, 0L)
line <- function(kind, i, start, end, text) {
  paste(chrom[i], "parathyroidSE", kind, start, end, ".", strand[i], ".",
        text, sep = "\t")
}
all <- seq_along(ranges)
bins <- line("exonic_part", all, start(ranges), end(ranges),
             sprintf('gene_id "%s"; transcripts "%s"; exonic_part_number "%s"',
                     gene, transcripts, number))
genes <- line("aggregate_gene", which(first), low[gene[first]], high[gene[first]],
              sprintf('gene_id "%s"', gene[first]))
lines <- c(genes, bins)[order(c(which(first) - 0.5, all))]
writeLines(lines, file.path(out, "flat.gff"))
for (name in colnames(counts)) {
  writeLines(paste0(gene, ":", number, "\t", as.integer(counts[, name])),
             file.path(out, paste0(name, ".txt")))
}
samples <- unique(runs[, c("name", "patient", "treatment", "time")])
samples$patient <- paste0("p", samples$patient)
write.csv(samples[order(samples$name), ], file.path(out, "samples.csv"), row.names = FALSE,
          quote = FALSE)

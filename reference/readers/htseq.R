# Usage: Rscript --vanilla reference/readers/htseq.R FOLDER ANNOTATION OUTPUT.csv
#
# Everything DEXSeqDataSetFromHTSeq reads from the count files *.txt of FOLDER and the
# flattened GFF file, for compare.py.
suppressPackageStartupMessages(library(DEXSeq))
args <- commandArgs(TRUE)
files <- sort(list.files(args[1], pattern = "fb\\.txt$", full.names = TRUE))
samples <- data.frame(row.names = sub("fb\\.txt$", "", basename(files)))
samples$condition <- factor(sub("[0-9]+$", "", rownames(samples)))
dxd <- DEXSeqDataSetFromHTSeq(files, samples, ~ sample + exon + condition:exon, args[2])
ranges <- rowRanges(dxd)
result <- data.frame(
  feature = rownames(dxd), gene = geneIDs(dxd), chrom = as.character(seqnames(ranges)),
  start = start(ranges), end = end(ranges), strand = as.character(strand(ranges)),
  transcripts = vapply(mcols(dxd)$transcripts, paste, "", collapse = "+")
)
counts <- featureCounts(dxd)
colnames(counts) <- rownames(samples)
write.csv(cbind(result, counts), args[3], row.names = FALSE, quote = FALSE)

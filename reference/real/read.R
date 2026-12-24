# Usage: Rscript --vanilla reference/real/read.R FOLDER ANNOTATION OUTPUT.csv
#
# Everything DEXSeqDataSetFromHTSeq reads from the count files ERR*.txt or p*.txt of FOLDER
# and from the flattened GFF file, for tables.py.
suppressPackageStartupMessages(library(DEXSeq))
args <- commandArgs(TRUE)
files <- sort(list.files(args[1], pattern = "^(ERR|p[0-9]).*\\.txt$", full.names = TRUE))
samples <- data.frame(row.names = sub("\\.txt$", "", basename(files)))
# The reader needs a condition. It does not change the counts.
samples$condition <- factor(rep(c("a", "b"), length.out = length(files)))
dxd <- DEXSeqDataSetFromHTSeq(files, samples, ~ sample + exon + condition:exon, args[2])
ranges <- rowRanges(dxd)
result <- data.frame(
  feature = rownames(dxd), gene_id = geneIDs(dxd), chrom = as.character(seqnames(ranges)),
  start = start(ranges), end = end(ranges), strand = as.character(strand(ranges)),
  transcripts = vapply(as.list(mcols(dxd)$transcripts), paste, "", collapse = "+")
)
counts <- featureCounts(dxd)
colnames(counts) <- rownames(samples)
write.csv(cbind(result, counts), args[3], row.names = FALSE, quote = FALSE)
cat("DEXSeq", as.character(packageVersion("DEXSeq")), nrow(result), "bins\n")

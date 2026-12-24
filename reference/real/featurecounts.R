# Usage: Rscript --vanilla reference/real/featurecounts.R TABLE.txt ANNOTATION.gff OUTPUT.csv
#
# Reads a featureCounts table with base R only and names each row by its position in the
# flattened annotation, for featurecounts.py.
args <- commandArgs(TRUE)
table <- read.delim(args[1], comment.char = "#", check.names = FALSE)
gff <- read.delim(args[2], header = FALSE, quote = "")
gff <- gff[gff$V3 == "exonic_part", ]
part <- function(name) sub(paste0('.*', name, ' "([^"]*)".*'), "\\1", gff$V9)
place <- function(...) paste(..., sep = " ")
label <- setNames(paste0(part("gene_id"), ":E", part("exonic_part_number")),
                  place(gff$V1, gff$V4, gff$V5, gff$V7))
stopifnot(!anyDuplicated(names(label)), nrow(gff) == nrow(table))
bin <- label[place(table$Chr, table$Start, table$End, table$Strand)]
stopifnot(!anyNA(bin))
write.csv(cbind(bin = unname(bin), table[, -(1:6)]), args[3], row.names = FALSE, quote = FALSE)

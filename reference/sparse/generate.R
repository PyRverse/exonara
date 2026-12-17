# Check fixed-dispersion sparse boundaries with real DEXSeq fits.
suppressPackageStartupMessages(library(DEXSeq))
stopifnot(getRversion()=="4.6.1", packageVersion("DEXSeq")=="1.58.0",
          packageVersion("DESeq2")=="1.52.0")
out <- "reference/sparse"
y <- rbind(absent=rep(0,6), validA=c(30,40,35,80,90,100), validB=c(75,70,85,20,30,25),
           emptyA=c(0,45,30,50,40,40), emptyB=c(0,43,35,52,39,42),
           separateA=c(0,0,0,21,25,30), separateB=c(13,15,20,25,21,15),
           belowA=c(1,0,0,1,0,0), belowB=rep(40,6),
           aboveA=c(1,1,0,1,1,0), aboveB=rep(40,6),
           nullA=c(24,25,26,25,27,24), nullB=c(26,23,24,27,26,28))
storage.mode(y) <- "integer"
colnames(y) <- paste0("s",1:6)
genes <- rep(c("valid","empty","separate","below","above","null"), c(3,rep(2,5)))
samples <- data.frame(condition=factor(rep(0:1,each=3)), row.names=colnames(y))
obj <- DEXSeqDataSet(y, samples, design=~sample+exon+condition:exon,
                    featureID=rownames(y), groupID=genes)
sizeFactors(obj) <- rep(1, ncol(obj))
obj <- DESeq2:::getBaseMeansAndVariances(obj)
mcols(obj)$allZero <- rowSums(y)==0L
dispersions(obj) <- rep(0.2,nrow(y))
obj <- testForDEU(obj)
res <- results(obj, independentFiltering=FALSE, cooksCutoff=FALSE)
stopifnot(identical(as.character(mcols(obj)$featureID), rownames(y)))
tab <- data.frame(feature=rownames(y), gene=genes, y, finite=is.finite(res$stat),
                  stat=res$stat, pvalue=res$pvalue, padj=res$padj)
write.csv(tab,file.path(out,"expected.csv"),row.names=FALSE)
print(tab[,c("feature","finite","stat","pvalue","padj")])

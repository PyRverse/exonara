suppressPackageStartupMessages(library(DEXSeq))
stopifnot(getRversion()=="4.6.1", packageVersion("DEXSeq")=="1.58.0",
          packageVersion("DESeq2")=="1.52.0")
simulate <- function(seed,n) {
    set.seed(seed)
    group <- rep(0:1,each=n/2)
    genes <- rep(sprintf("g%02d",1:24),each=3)
    mu <- outer(runif(72,80,300),seq(.65,1.35,length.out=n))
    mu[c(1,4,7,10),group==1] <- 5*mu[c(1,4,7,10),group==1]
    mu[13:24,group==1] <- 2*mu[13:24,group==1]
    y <- matrix(rnbinom(length(mu),mu=mu,size=1/c(.05,.15,.3)),72,
                dimnames=list(sprintf("e%02d",1:72),paste0("s",1:n)))
    y[72,] <- rep(c(10,4000),length.out=n)
    sample <- data.frame(condition=factor(group),row.names=colnames(y))
    d <- DEXSeqDataSet(y,sample,design=~sample+exon+condition:exon,
                       featureID=rownames(y),groupID=genes)
    d <- estimateSizeFactors(d)
    if(n==4) {
        x <- DEXSeq:::rmDepCols(model.matrix(design(d),as.data.frame(colData(d))))
        d <- DESeq2::estimateDispersionsGeneEst(d,modelMatrix=x,niter=10,quiet=TRUE)
        d <- DESeq2::estimateDispersionsFit(d,fitType="mean",quiet=TRUE)
        d <- DESeq2::estimateDispersionsMAP(d,modelMatrix=x,dispPriorVar=.25,quiet=TRUE)
    } else d <- estimateDispersions(d,fitType="mean",quiet=TRUE)
    meta <- mcols(d)
    res <- results(testForDEU(d),independentFiltering=FALSE,cooksCutoff=FALSE)
    stopifnot(all(meta$featureID==rownames(y)))
    data.frame(id=rownames(y),gene=genes,y,raw=meta$dispGeneEst,trend=meta$dispFit,
               final=dispersions(d),outlier=meta$dispOutlier,bh=res$padj,
               size_factor=rep(sizeFactors(d)[1:n],length.out=72))
}
if (sys.nframe() == 0L) {
    args <- commandArgs(TRUE)
    stopifnot(length(args)==1L || (length(args)==2L && args[2]=="--holdout"))
    shift <- if(length(args)==2L) 200L else 0L
    for(n in c(4,6)) for(i in 1:12) {
        seed <- shift + (if(n==4) 86100+i else 86200+i)
        path <- file.path(args[1],paste0(seed,".csv"))
        stopifnot(!file.exists(path))
        result <- tryCatch(simulate(seed,n),error=function(e) data.frame(error=conditionMessage(e)))
        write.csv(result,path,row.names=FALSE)
    }
}

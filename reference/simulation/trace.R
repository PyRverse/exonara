# Capture the last raw search before grid selection for the four divergent bins.
source("reference/simulation/generate.R")
out <- commandArgs(TRUE)[1]
stopifnot(!file.exists(out))
original <- DESeq2:::fitDispWrapper
capture <- new.env()
trace("fitDispWrapper", where=asNamespace("DESeq2"), print=FALSE, tracer=quote({
    if (!usePriorSEXP) {
        # The native routine may mutate log_alphaSEXP. Snapshot before entry.
        for (id in capture$ids) {
            if (id %in% rownames(ySEXP)) {
                capture[[id]] <- serialize(mget(names(formals(original)), environment()), NULL)
            }
        }
    }
}))
targets <- list("86106"="g24:e71", "86112"="g23:e67",
                "86209"=c("g01:e01","g09:e26"))
rows <- list()
for (seed in names(targets)) {
    capture$ids <- targets[[seed]]
    n <- if (as.integer(seed)<86200) 4 else 6
    ref <- simulate(as.integer(seed),n)
    for (id in capture$ids) {
        args <- unserialize(capture[[id]])
        i <- match(id,rownames(args$ySEXP))
        start <- args$log_alphaSEXP[i]
        fit <- do.call(original,args)
        args <- unserialize(capture[[id]])
        stopifnot(args$kappa_0SEXP==1)
        args$log_alphaSEXP[i] <- start + fit$initial_dlp[i]
        trial <- do.call(original,args)
        encode <- function(x) paste(sprintf("%.17g",x),collapse=" ")
        rows[[id]] <- data.frame(seed,id,iterations=fit$iter[i],
            start=encode(start),score=encode(fit$initial_dlp[i]),
            gain=encode(trial$initial_lp[i]-fit$initial_lp[i]),
            counts=encode(args$ySEXP[i,]),mu=encode(args$mu_hatSEXP[i,]))
    }
}
write.csv(do.call(rbind,rows),out,row.names=FALSE)

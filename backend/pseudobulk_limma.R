# Only numeric matrices enter R. A and B are stacked in matched donor order.
args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(limma))
stopifnot(as.character(packageVersion("limma")) == args[1])
nA <- as.integer(args[2])
nB <- as.integer(args[3])
paired <- args[4] == "paired"
x <- as.matrix(read.delim("counts.tmp", header=FALSE, check.names=FALSE))
lib <- scan("library.tmp", quiet=TRUE)
stopifnot(ncol(x)==nA+nB, length(lib)==ncol(x), all(lib>0))
armA <- c(rep(1, nA), rep(0, nB))
if (paired) {
    stopifnot(nA==nB)
    donor <- factor(rep(seq_len(nA),2))
    design <- model.matrix(~donor+armA)
} else {
    design <- model.matrix(~armA)
}
stopifnot(qr(design)$rank==ncol(design), nrow(design)>ncol(design))
v <- voom(x, design, lib.size=lib, normalize.method="none", plot=FALSE)
fit <- eBayes(lmFit(v,design))
idx <- ncol(design)
se <- fit$stdev.unscaled[,idx]*sqrt(fit$s2.post)
half <- qt(.975,fit$df.total)*se
fc <- fit$coefficients[,idx]
out <- data.frame(log2fc=fc, p_value=fit$p.value[,idx], ci_low=fc-half, ci_high=fc+half)
write.table(out,"fit.tmp",sep="\t",row.names=FALSE,quote=FALSE)


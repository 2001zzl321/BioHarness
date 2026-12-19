# Called with Rscript --vanilla inside a private, short-lived directory.
suppressPackageStartupMessages(library(CellChat))
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
expr <- as(readMM("data.mtx"), "CsparseMatrix")
gene <- read.csv("genes.csv", colClasses = "character", na.strings = NULL)$gene
lab <- paste0("G", scan("groups.txt", what = integer(), quiet = TRUE))
dirs <- read.table("directions.txt", col.names = c("source", "target"))
rownames(expr) <- gene
colnames(expr) <- paste0("C", seq_along(lab))
meta <- data.frame(labels = factor(lab), samples = factor("one"), row.names = colnames(expr))
cc <- createCellChat(object = expr, meta = meta, group.by = "labels")
cc@DB <- CellChatDB.human
cc <- subsetData(cc)
if (nrow(cc@data.signaling) < 3) quit(status = 12L)
de <- list(object = cc, thresh.pc = as.numeric(args[3]))
if ("do.fast" %in% names(formals(identifyOverExpressedGenes))) de$do.fast <- FALSE
cc <- do.call(identifyOverExpressedGenes, de)
cc <- identifyOverExpressedInteractions(cc)
if (nrow(cc@LR$LRsig) == 0) quit(status = 12L)
cc <- computeCommunProb(cc, type = "triMean", raw.use = TRUE,
                        population.size = FALSE, nboot = as.integer(args[1]),
                        seed.use = as.integer(args[2]))
pr <- cc@net$prob
pv <- cc@net$pval
stopifnot(identical(dimnames(pr), dimnames(pv)), identical(dim(pr), dim(pv)))
ids <- dimnames(pr)[[3]]
db <- cc@LR$LRsig[ids, , drop = FALSE]
stopifnot(identical(ids, rownames(db)))
rows <- lapply(seq_len(nrow(dirs)), function(i) {
  s <- dirs$source[i]
  t <- dirs$target[i]
  a <- paste0("G", s)
  b <- paste0("G", t)
  data.frame(source = s, target = t, ligand = db$ligand, receptor = db$receptor,
             score = as.numeric(pr[a, b, ]), engine_p = as.numeric(pv[a, b, ]),
             interaction = ids, pathway = db$pathway_name)
})
write.csv(do.call(rbind, rows), "stats.csv", row.names = FALSE, fileEncoding = "UTF-8")
writeLines(c(as.character(packageVersion("CellChat")), as.character(nrow(cc@DB$interaction))), "meta.txt")

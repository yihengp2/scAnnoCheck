library(SeuratObject)
library(Matrix)
cache <- Sys.getenv("SC_CACHE","data")
dir.create(cache,showWarnings=FALSE,recursive=TRUE)
dir.create("results",showWarnings=FALSE)
options(timeout=3600)
fetch <- function(name,file) {
  if (!file.exists(file)) {
    tmp <- paste0(file,".part")
    download.file(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164378/suppl/",name),tmp,mode="wb")
    stopifnot(file.rename(tmp,file))
  }
}
meta <- file.path(cache,"meta.gz")
raw <- file.path(cache,"raw.tar")
fetch("GSE164378_sc.meta.data_3P.csv.gz",meta)
parts <- paste0("GSM5008738_ADT_3P-",c("barcodes.tsv.gz","features.tsv.gz","matrix.mtx.gz"))
if (!all(file.exists(file.path(cache,parts)))) {
  fetch("GSE164378_RAW.tar",raw)
  untar(raw,files=parts,exdir=cache)
}
files <- c(meta,file.path(cache,parts))
write.csv(data.frame(file=basename(files),md5=unname(tools::md5sum(files))),"results/inputs.csv",row.names=FALSE)
d <- read.csv(gzfile(meta),row.names=1)
bc <- readLines(gzfile(files[2]))
features <- read.delim(gzfile(files[3]),header=FALSE)[[1]]
stopifnot(!anyDuplicated(bc),setequal(bc,rownames(d)),length(bc)==161764,length(features)==228)
d <- d[bc,]
a <- as(readMM(gzfile(files[4])),"CsparseMatrix")
dimnames(a) <- list(make.unique(features),bc)
print(summary(colSums(a)-d$nCount_ADT))
tot <- colSums(a)
stopifnot(all(tot>0),cor(tot,d$nCount_ADT)>0.95)
write.csv(data.frame(n=length(tot),matched=sum(tot==d$nCount_ADT),cor=cor(tot,d$nCount_ADT),median_diff=median(tot-d$nCount_ADT)), "results/qc.csv",row.names=FALSE)
d$geo_total <- d$nCount_ADT
d$nCount_ADT <- d$nFeature_ADT <- NULL
obj <- CreateSeuratObject(counts=a,assay="ADT",meta.data=d,project="GSE164378")
stopifnot(identical(colnames(obj),bc))
# Per-cell log normalization. LODO ridge on one-hot targets, unpenalized intercept.
X <- cbind(1,log1p(t(as.matrix(a))*(1e4/tot)))
rm(a)
lev <- sort(unique(d$celltype.l1),method="radix")
Y <- outer(d$celltype.l1,lev,"==")*1
scores <- Y*NA_real_
XX <- crossprod(X)
XY <- crossprod(X,Y)
for (don in unique(d$donor)) {
  test <- d$donor==don
  # All three visits of this donor excluded from training.
  held <- X[test,,drop=FALSE]
  B <- solve(XX-crossprod(held)+diag(c(0,rep(sum(!test)*0.01,ncol(X)-1))),
             XY-crossprod(held,Y[test,,drop=FALSE]))
  scores[test,] <- X[test,,drop=FALSE] %*% B
  message(don)
}
first <- max.col(scores,ties.method="first")
obj$pred <- lev[first]
scores[cbind(seq_len(nrow(scores)),first)] <- -Inf
obj$second <- lev[max.col(scores,ties.method="first")]
saveRDS(obj,file.path(cache,"obj.rds"),compress=FALSE)
print(table(obj$pred,obj$celltype.l1))


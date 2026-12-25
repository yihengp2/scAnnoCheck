library(scAnnoCheck)
v <- read.csv("results/contrasts.csv")
d <- read.csv("results/labels.csv")
mat <- as.matrix(expand.grid(rep(list(0:1),16)))
checks <- lapply(seq_len(nrow(v)),function(i) {
  r <- v[i,]
  a <- d[d$time %in% c(0,r$visit),]
  id <- paste(a$donor,a$time,sep="::")
  split_id <- factor(id)
  sign <- ifelse(a$time==0,-1,1)
  # Independent empirical effects if each donor-visit uses all labels from one source.
  delta <- tapply(sign*((a$pred==r$target)-(a$celltype.l1==r$target)),split_id,mean)/8
  edits <- tapply((a$pred==r$target)!=(a$celltype.l1==r$target),split_id,sum)
  vals <- as.vector(r$author+mat%*%delta)
  m <- as.vector(mat%*%edits)
  p <- read.csv("results/plans.csv")
  z <- p[p$visit==r$visit & p$target==r$target,]
  fit <- anno_check(z,r$visit)
  b <- anno_bounds(fit,m)
  bad <- sum(vals<b$lower-1e-12 | vals>b$upper+1e-12)
  flip <- vals*base::sign(r$author)<=1e-12
  minimum <- min(c(Inf,m[flip]))
  stopifnot(bad==0,minimum>=r$minimum,abs(tail(vals,1)-r$ADT)<1e-12)
  data.frame(visit=r$visit,target=r$target,patterns=length(vals),outside=bad,
             changed=sum(flip),block_minimum=minimum,block_lower=min(vals),block_upper=max(vals))
})
checks <- do.call(rbind,checks)
print(checks)
write.csv(checks,"results/blocks.csv",row.names=FALSE)

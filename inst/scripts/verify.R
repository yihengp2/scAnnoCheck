library(scAnnoCheck)
set.seed(7103)
# Independent oracle: enumerate every feasible signed change vector.
oracle <- function(i) {
  s <- sample(3:6,1)
  n <- sample(1:6,s,TRUE)
  y <- rbinom(s,n,0.4)
  g <- seq_len(s)<=sample.int(s-1L,1)
  d <- data.frame(sample=seq_len(s),group=g,total=n,observed=y,
                  loss=rbinom(s,y,0.7),gain=rbinom(s,n-y,0.7))
  cap <- sample(0:4,s,TRUE)
  x <- anno_check(d,TRUE,cap)
  options <- Map(function(a,b,c) seq(-min(a,c), min(b,c)),d$loss,d$gain,cap)
  h <- as.matrix(expand.grid(options))
  cost <- rowSums(abs(h))
  p <- sweep(sweep(h,2,y,"+"),2,n,"/")
  eff <- rowMeans(p[,g,drop=FALSE])-rowMeans(p[,!g,drop=FALSE])
  base <- eff[cost==0]
  if (abs(base)<1e-12) base <- 0
  m <- min(c(Inf,cost[sign(base)*eff<=1e-12]))
  rev <- if(base==0) NA_real_ else min(c(Inf,cost[sign(base)*eff< -1e-12]))
  z <- anno_bounds(x,0:sum(n))
  ref <- vapply(z$budget,function(b) range(eff[cost<=b]),numeric(2))
  err <- max(abs(ref-rbind(z$lower,z$upper)))
  stopifnot(abs(x$effect-base)<1e-12,x$minimum==m,
            isTRUE(all.equal(x$reversal,rev)),err<1e-12,
            all(diff(z$lower)<=1e-12),all(diff(z$upper)>= -1e-12))
  if (is.finite(m)) {
    a <- x$plan$change
    q <- (y+a)/n
    stopifnot(sum(abs(a))==m, all(abs(a)<=cap),all(a>= -d$loss & a<=d$gain),
              sign(base)*(mean(q[g])-mean(q[!g]))<=1e-12)
  }
  data.frame(id=i,effect=base,optimal=m,computed=x$minimum,reversal=rev,
             states=nrow(h),budgets=nrow(z),max_error=err)
}
verification <- do.call(rbind,lapply(1:500,oracle))
print(summary(verification))
d <- anno_counts(c("A","A","B","B"),c("C","C","D","D"),
                 c("x","y","x","x"),"x",list(NULL,"x","y",NULL))
stopifnot(anno_check(d,"D")$minimum==1,anno_check(d,"D")$reversal==2,
          is.infinite(anno_check(d,"D",0)$minimum))
example4 <- data.frame(sample=1:4,group=c(0,0,1,1),total=c(1000,2000),
                       observed=c(100,240,180,400))
example4$loss <- example4$observed
example4$gain <- example4$total-example4$observed
x4 <- anno_check(example4,1)
stopifnot(x4$minimum==160,x4$reversal==161,
          inherits(try(anno_bounds(x4,-1),silent=TRUE),"try-error"))

library(scAnnoCheck)
set.seed(20261224)
# One target vs rest, unequal sample sizes. g=1 is case.
contrast <- function(y,g,n) mean(y[g==1]/n[g==1])-mean(y[g==0]/n[g==0])
simulate_one <- function(i) {
  g <- rep(0:1,each=10)
  n <- sample(500:3000,20)
  p <- plogis(qlogis(0.12+0.04*g)+rnorm(20,0,0.16))
  truth <- rbinom(20,n,p)
  fn <- rbinom(20,truth,0.10-0.06*g)
  fp <- rbinom(20,n-truth,0.01+0.03*g)
  y <- truth-fn+fp
  # Synthetic, optimistic candidate set: every error plus 8% of correct labels.
  loss <- fp+rbinom(20,truth-fn,0.08)
  gain <- fn+rbinom(20,n-truth-fp,0.08)
  d <- data.frame(sample=sprintf("S%02d",1:20),group=g,total=n,
                  observed=y,loss=loss,gain=gain,truth=truth,fn=fn,fp=fp)
  x <- anno_check(d,1)
  E <- sum(fn+fp)
  actual <- contrast(truth,g,n)
  # Stress tests: too small a budget, or a candidate set missing many errors.
  b <- anno_bounds(x,c(E,floor(E/4)))
  restricted <- d
  restricted$loss <- rbinom(20,fp,0.2)+rbinom(20,truth-fn,0.005)
  restricted$gain <- rbinom(20,fn,0.2)+rbinom(20,n-truth-fp,0.005)
  r <- anno_bounds(anno_check(restricted,1),E)
  unrestricted <- transform(d,loss=observed,gain=total-observed)
  u <- anno_bounds(anno_check(unrestricted,1),E)
  z <- rbind(b,r,u)
  z$scenario <- c("Eligible","Quarter budget","Missing candidates","Unrestricted")
  z$id <- i
  z$truth <- actual
  z$observed <- x$effect
  z$errors <- E
  z$covered <- z$lower<=actual+1e-12 & z$upper>=actual-1e-12
  z$width_pp <- 100*(z$upper-z$lower)
  z$minimum_primary <- x$minimum
  list(d=d,x=x,results=z)
}
runs <- lapply(1:500,simulate_one)
results <- do.call(rbind,lapply(runs,function(v) v$results))
stopifnot(all(results$covered[results$scenario=="Eligible"]),
          all(results$covered[results$scenario=="Unrestricted"]))
out <- aggregate(cbind(covered,width_pp)~scenario,results,mean)
print(out)
demo <- runs[[1]]
print(demo$x)
print(demo$results)
curve_data <- anno_bounds(demo$x,0:floor(demo$x$total*0.08))

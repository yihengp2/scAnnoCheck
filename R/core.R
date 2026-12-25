# Collapse one target versus all other labels. Each row represents one cell.
anno_counts <- function(sample, group, label, target, candidates = NULL) {
  n <- length(label)
  if (!n || length(target)!=1L || length(sample)!=n || length(group)!=n ||
      anyNA(c(sample, group, label, target))) stop("Check lengths and missing labels.")
  id <- as.character(sample)
  g <- as.character(group)
  k <- match(id, unique(id))
  first <- !duplicated(id)
  if (any(g != g[first][k])) stop("Each sample must belong to one group.")
  hit <- as.character(label)==as.character(target)
  change <- rep(TRUE,n)
  if (!is.null(candidates)) {
    if (!is.list(candidates) || length(candidates)!=n)
      stop("Supply one list element per cell.")
    change <- vapply(seq_len(n), function(i) {
      v <- candidates[[i]]
      if (anyNA(v)) stop("Missing candidate.")
      any((as.character(v)==as.character(target)) != hit[i])
    }, logical(1))
  }
  count <- function(mask) tabulate(k[mask], nbins=sum(first))
  data.frame(sample=id[first],group=g[first],total=tabulate(k),
             observed=count(hit), loss=count(hit & change), gain=count(!hit & change))
}

# Rows with equal marginal gain form a block. No per-cell expansion needed.
blocks <- function(w, capacity) {
  i <- order(w, decreasing=TRUE)
  i <- i[capacity[i]>0]
  list(i=i, w=w[i], n=capacity[i], end=cumsum(capacity[i]),
       value=cumsum(w[i]*capacity[i]))
}

gain_at <- function(b, m) {
  j <- findInterval(m,b$end)
  extra <- c(b$w,0)[j+1L]
  c(0,b$value)[j+1L]+(m-c(0,b$end)[j+1L])*extra
}

# Binary search over integer counts for a monotone predicate.
crossing <- function(b, threshold, strict) {
  ok <- function(k) {
    x <- gain_at(b,k)
    if (strict) x > threshold else x >= threshold
  }
  hi <- sum(b$n)
  if (!ok(hi)) return(Inf)
  lo <- 0
  while (lo<hi) {
    mid <- floor((lo+hi)/2)
    if (ok(mid)) hi <- mid else lo <- mid+1
  }
  lo
}

anno_check <- function(counts, case, cap = NULL, tol = 1e-12) {
  d <- counts
  fields <- c("total","observed","loss","gain")
  if (!is.data.frame(d) || !all(c("sample","group",fields) %in% names(d)) ||
      anyNA(d$sample) || anyDuplicated(d$sample) || anyNA(d$group) ||
      length(unique(d$group))!=2L || length(case)!=1L || !(case %in% d$group))
    stop("Need two groups, a valid case and unique sample IDs.")
  whole <- function(x) is.numeric(x) && all(is.finite(x) & x>=0 & x==floor(x))
  if (!all(vapply(d[fields],whole,logical(1))) || any(d$total==0) ||
      any(d$loss>d$observed | d$gain>d$total-d$observed))
    stop("Invalid counts or eligibility.")
  if (!is.numeric(tol) || length(tol)!=1L || !is.finite(tol) || tol<0)
    stop("Invalid tolerance.")
  if (is.null(cap)) cap <- d$total
  if (!whole(cap) || !length(cap) %in% c(1L,nrow(d))) stop("Invalid cap.")
  is_case <- as.character(d$group)==as.character(case)
  a <- ifelse(is_case,1/sum(is_case),-1/sum(!is_case))/d$total
  delta <- sum(a*d$observed)
  if (abs(delta)<=tol) delta <- 0
  down <- blocks(abs(a),pmin(as.numeric(cap),ifelse(is_case,d$loss,d$gain)))
  up <- blocks(abs(a),pmin(as.numeric(cap),ifelse(is_case,d$gain,d$loss)))
  b <- if (delta>=0) down else up
  m <- crossing(b,abs(delta)-tol,FALSE)
  rev <- if (delta==0) NA_real_ else crossing(b,abs(delta)+tol,TRUE)
  plan <- numeric(nrow(d))
  if (is.infinite(m)) plan[] <- NA_real_ else if (m>0) {
    used <- pmin(b$n,pmax(0,m-(b$end-b$n)))
    plan[b$i] <- -sign(delta)*sign(a[b$i])*used
  }
  d$change <- plan
  d$after <- d$observed+plan
  N <- sum(as.numeric(d$total))
  structure(list(case=case,effect=delta,total=N,minimum=m,fraction=m/N,
                 reversal=rev,plan=d,down=down,up=up,tol=tol),class="anno_check")
}

anno_bounds <- function(x, budget) {
  if (!inherits(x,"anno_check") || !is.numeric(budget) || !length(budget) ||
      any(!is.finite(budget) | budget<0 | budget>x$total | budget!=floor(budget)))
    stop("Use integer cell budgets between zero and total.")
  clean <- function(v) ifelse(abs(v)<=x$tol,0,v)
  lo <- clean(x$effect-gain_at(x$down,budget))
  hi <- clean(x$effect+gain_at(x$up,budget))
  data.frame(budget=budget,fraction=budget/x$total,lower=lo,upper=hi,
             robust=lo>0 | hi<0)
}

print.anno_check <- function(x,...) {
  cat(sprintf("Case - control: %+.4f pp | minimum to lose sign: %g / %g | strict reversal: %g\n",
              100*x$effect,x$minimum,x$total,x$reversal))
  invisible(x)
}

plot.anno_check <- function(x, ..., max_budget=x$total) {
  z <- anno_bounds(x,unique(round(seq(0,max_budget,length.out=501))))
  u <- 100*z$fraction
  graphics::plot(u,100*z$lower,type="n",ylim=100*range(0,z$lower,z$upper),
       xlab="Relabeling budget (%)",ylab="Case - control (percentage points)",...)
  graphics::polygon(c(u,rev(u)),100*c(z$lower,rev(z$upper)),col="#CBECE8",border=NA)
  graphics::abline(h=0,col="#35435B")
  graphics::lines(u,100*z$lower,col="#006F69",lwd=2)
  graphics::lines(u,100*z$upper,col="#006F69",lwd=2)
  if (is.finite(x$minimum)) graphics::abline(v=100*x$fraction,col="#CA4E24",lty=2)
  invisible(z)
}

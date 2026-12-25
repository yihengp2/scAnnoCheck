\name{anno_check}
\alias{anno_counts}
\alias{anno_check}
\alias{anno_bounds}
\alias{plot.anno_check}
\alias{print.anno_check}
\title{Sharp bounds for differences of mean sample proportions}
\description{Find the fewest independent unit-cost label changes needed to
lose the direction of an observed sample contrast.}
\usage{
anno_counts(sample, group, label, target, candidates = NULL)
anno_check(counts, case, cap = NULL, tol = 1e-12)
anno_bounds(x, budget)
\method{plot}{anno_check}(x, ..., max_budget = x$total)
\method{print}{anno_check}(x, ...)
}
\arguments{
\item{sample, group, label}{Cell-level sample identifiers, group and current labels.}
\item{target}{One target label versus all others.}
\item{candidates}{List of allowed alternative labels per cell. Keeping the label
is always allowed. An empty element locks the cell. NULL permits all changes.}
\item{counts}{Data frame with unique sample, group, total, observed target
count, loss (eligible targets), gain (eligible non-targets).}
\item{case}{Case level. The other of two groups is the control.}
\item{cap}{Optional scalar or vector of sample-specific integer edit limits
in row order. Default is unrestricted within eligibility.}
\item{tol}{Absolute numerical tolerance on proportion scale for zero.}
\item{x}{Result of anno_check.}
\item{budget}{Vector of integer upper limits on total changed cells.}
\item{max_budget}{Maximum edit count for display.}
\item{...}{Additional plot arguments or unused print arguments.}
}
\details{Each sample has equal weight within group. Denominators stay fixed.
Changing one label impacts the contrast by the reciprocal of sample size
times group sample count in the denominator. For either direction, take
the largest eligible impacts first up to sample caps. This gives attainable
extrema. Bounds are conditional sensitivity limits, not confidence intervals.
The minimum may skip zero. An unreachable threshold returns Inf.}
\value{anno_counts returns sample counts. anno_check returns an object with
effect (case minus control), minimum (loss of original strict sign), fraction,
reversal (strict opposite sign, NA for a zero baseline), total, plan
(signed target count changes for one minimum solution), internal blocks and
tolerance. anno_bounds returns a data frame of lower and upper endpoints,
budget, fraction and sign robustness. Plot and print invisibly return the
plotted data and the object, respectively.}
\examples{
d <- anno_counts(c(1,1,2,2), c("C","C","D","D"), c("a","b","a","a"), "a")
fit <- anno_check(d, "D")
print(fit)
anno_bounds(fit, 0:4)
plot(fit)
}

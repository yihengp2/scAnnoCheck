\name{anno_seurat}
\alias{anno_seurat}
\title{Analyze a two-level Seurat metadata contrast}
\description{Uses Seurat metadata without accessing expression matrices.}
\usage{
anno_seurat(object, label, sample, group, case, control, target,
            candidates = NULL, paired = FALSE, cap = NULL, tol = 1e-12)
}
\arguments{
\item{object}{A Seurat object.}
\item{label, sample, group}{Metadata column names for labels, donor IDs and conditions.}
\item{case, control}{Two selected levels. Other levels are excluded.}
\item{target}{One observed label to compare against all others.}
\item{candidates}{Optional character vector of metadata column names containing
alternative labels. Each nonempty nonmissing entry is an allowed alternative.
NULL allows any relabeling.}
\item{paired}{Require each donor at both levels. Repeated cells from the same
donor and level are pooled. The difference of means is then the mean paired
difference. No inference or paired test is performed.}
\item{cap}{Maximum edits per sample, scalar or named by donor or donor::group.}
\item{tol}{Numerical tolerance on proportion scale.}
}
\value{An \code{\link{anno_check}} result with target, paired, control and
a donor column in the plan. The input object is unchanged.}

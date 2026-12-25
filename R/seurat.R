# Only access metadata. No assay read, conversion or modification.
anno_seurat <- function(object, label, sample, group, case, control, target,
                        candidates=NULL, paired=FALSE, cap=NULL, tol=1e-12) {
  if (!inherits(object,"Seurat") || !requireNamespace("SeuratObject",quietly=TRUE))
    stop("Supply a Seurat object with SeuratObject installed.")
  md <- object[[]]
  keys <- c(label,sample,group,candidates)
  if (!all(lengths(list(label,sample,group,case,control,target,paired))==1L) ||
      !is.logical(paired) || anyNA(c(keys,case,control,target,paired)) ||
      !all(keys %in% names(md)) || as.character(case)==as.character(control) ||
      (!is.null(candidates) && (!is.character(candidates) || !length(candidates))))
    stop("Check metadata columns, contrast levels and target.")
  if (anyNA(md[[group]])) stop("Missing group.")
  md <- md[as.character(md[[group]]) %in% as.character(c(control,case)),,drop=FALSE]
  id <- as.character(md[[sample]])
  g <- as.character(md[[group]])
  y <- as.character(md[[label]])
  if (anyNA(id) || anyNA(y) || length(unique(g))!=2 || !target %in% y)
    stop("Check groups, donor IDs and target label.")
  if (paired) {
    if (any(table(id,g)==0)) stop("Paired contrasts require complete donors.")
    sid <- as.character(interaction(id,g,drop=TRUE,sep="::"))
    if (length(unique(sid))!=2*length(unique(id))) stop("Ambiguous pair ID.")
  } else sid <- id
  d <- anno_counts(sid,g,y,target)
  d$donor <- id[match(d$sample,sid)]
  if (!is.null(candidates)) {
    ok <- rep(FALSE,length(y))
    for (key in candidates) {
      alt <- as.character(md[[key]])
      ok <- ok | (!is.na(alt) & nzchar(alt) & ((alt==target)!=(y==target)))
    }
    k <- match(sid,d$sample)
    d$loss <- tabulate(k[ok & y==target],nrow(d))
    d$gain <- tabulate(k[ok & y!=target],nrow(d))
  }
  if (length(cap)>1L) {
    if (is.null(names(cap)) || anyDuplicated(names(cap)) || !all(d$sample %in% names(cap)))
      stop("Name each cap by sample ID (donor::group for pairs).")
    cap <- cap[d$sample]
  }
  fit <- anno_check(d,as.character(case),cap,tol)
  fit$target <- target
  fit$paired <- paired
  fit$control <- control
  fit
}

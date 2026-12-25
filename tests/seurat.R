library(scAnnoCheck)
if (requireNamespace("SeuratObject",quietly=TRUE)) {
  m <- matrix(1L,3,12,dimnames=list(letters[1:3],paste0("c",1:12)))
  z <- SeuratObject::CreateSeuratObject(m)
  z$donor <- rep(c("P1","P2"),each=6)
  z$time <- rep(0:2,each=2,times=2)
  z$lab <- rep(c("x","y","x","x","y","y"),2)
  z$alt <- ifelse(z$time==1,"y",NA_character_)
  f <- function(...) anno_seurat(z,"lab","donor","time",1,0,"x",...)
  a <- f(paired=TRUE,candidates="alt")
  stopifnot(a$total==8,a$effect==0.5,a$minimum==2,a$reversal==3,
            sum(a$plan$gain)==0,sum(a$plan$loss)==4,
            is.infinite(f(paired=TRUE,cap=0)$minimum),
            inherits(try(f(),silent=TRUE),"try-error"))
  z$time[1:2] <- 2
  stopifnot(inherits(try(f(paired=TRUE),silent=TRUE),"try-error"))
}

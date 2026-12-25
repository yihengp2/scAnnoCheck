library(scAnnoCheck)
library(SeuratObject)
cache <- Sys.getenv("SC_CACHE","data")
obj <- readRDS(file.path(cache,"obj.rds"))
d <- obj[[]]
stopifnot(all(table(d$donor,d$time)>0),all(d$time %in% c(0,2,7)))
save_table <- function(x,name) write.csv(x,paste0("results/",name,".csv"),row.names=FALSE)
save_table(as.data.frame(table(d$donor,d$time,d$celltype.l1),responseName="cells"),"counts")
save_table(as.data.frame(table(author=d$celltype.l1,ADT=d$pred)),"confusion")
save_table(aggregate(list(agreement=d$pred==d$celltype.l1),d[c("donor","time")],mean),"agreement")
save_table(data.frame(barcode=rownames(d),d[c("donor","time","celltype.l1","pred","second")]),"labels")
cat("Agreement",mean(d$pred==d$celltype.l1),"\n")
ans <- plans <- curves <- paired <- list()
for (visit in c(2,7)) for (k in sort(unique(d$celltype.l1),method="radix")) {
  key <- paste(visit,k)
  fit <- function(lab,alt=NULL) anno_seurat(obj,lab,"donor","time",visit,0,k,alt,paired=TRUE)
  au <- fit("celltype.l1")
  f <- fit("celltype.l1","pred")
  pr <- fit("pred","second")
  # Verify effects independently via the donor by visit matrix.
  effect <- function(col) {
    p <- tapply(d[[col]]==k,list(d$donor,d$time),mean)
    p[,as.character(visit)]-p[,"0"]
  }
  ref <- effect("celltype.l1")
  alt <- effect("pred")
  paired[[key]] <- data.frame(visit,target=k,donor=names(ref),author=ref,ADT=alt)
  E <- sum(f$plan$loss+f$plan$gain)
  b <- anno_bounds(f,E)
  t2 <- anno_bounds(pr,E)
  inside <- function(z,e) e>=z$lower-1e-12 && e<=z$upper+1e-12
  stopifnot(abs(mean(ref)-f$effect)<1e-12,abs(mean(alt)-pr$effect)<1e-12,
            inside(b,mean(alt)),au$minimum<=f$minimum)
  for (objfit in list(f,au,pr)) {
    m <- objfit$minimum
    if (is.finite(m) && m>0) {
      br <- anno_bounds(objfit,c(m-1,m))
      z <- objfit$plan
      val <- with(z,mean(after[group==visit]/total[group==visit])-mean(after[group==0]/total[group==0]))
      stopifnot(br$robust[1],!br$robust[2],sign(objfit$effect)*val<=1e-12,sum(abs(z$change))==m)
    }
  }
  ans[[key]] <- data.frame(visit,target=k,N=f$total,author=mean(ref),ADT=mean(alt),
    same_sign=sign(mean(ref))==sign(mean(alt)),disagreements=E,unrestricted=au$minimum,
    minimum=f$minimum,reversal=f$reversal,minimum_pct=f$fraction*100,
    lower=b$lower,upper=b$upper,pred2_lower=t2$lower,pred2_upper=t2$upper,
    author_in_pred2=inside(t2,mean(ref)),donors_same=sum(sign(ref)==sign(alt)))
  plans[[key]] <- data.frame(visit,target=k,f$plan)
  curves[[key]] <- data.frame(visit,target=k,anno_bounds(f,unique(c(round(seq(0,E,length.out=151)),if(is.finite(f$minimum)) f$minimum))))
}
summary_data <- do.call(rbind,ans)
save_table(summary_data,"contrasts")
save_table(do.call(rbind,plans),"plans")
save_table(do.call(rbind,paired),"paired")
save_table(do.call(rbind,curves),"curves")
print(summary_data[,c("author","ADT","disagreements","minimum","minimum_pct","author_in_pred2")])
capture.output(sessionInfo(),file="results/session.txt")

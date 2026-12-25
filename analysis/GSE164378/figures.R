v <- read.csv("results/contrasts.csv")
w <- read.csv("results/blocks.csv")
p <- read.csv("results/paired.csv")
b <- read.csv("results/curves.csv")
stopifnot(all(v$target==w$target),all(v$visit==w$visit))
ink <- "#142F45"; teal <- "#00756F"; rust <- "#C04720"; mid <- "#50677A"
line <- "#D9E3E8"; blue <- "#3756A0"
start_plot <- function(name,h) {
  png(paste0("results/",name,".png"),width=2400,height=h*2,res=180,pointsize=12,type="cairo",bg="#F6F9FB")
  par(mar=rep(0,4),xpd=NA,xaxs="i",yaxs="i",family=Sys.getenv("SC_FONT",if(.Platform$OS.type=="windows")"Microsoft YaHei" else "sans"))
  plot.new();plot.window(c(0,1200),c(0,h))
}
tx <- function(x,y,s,size=1,col=ink,a=0,bold=FALSE)
  text(x,y,s,cex=size,col=col,adj=c(a,.5),font=if(bold)2 else 1)
start_plot("overview",834)
tx(42,797,"scAnnoCheck     /     GSE164378     /     3' CITE-seq                         8 donors    /    161,764 cells",.98,teal,bold=TRUE)
tx(40,741,"Both methods agree on direction, but 7 of 16 contrasts can reverse",1.62,bold=TRUE)
tx(42,696,"Follow-up minus baseline in percentage points, averaged across donors. Each cell can take either the published label or the ADT prediction.",1,mid)
for (j in 1:2) {
  x <- 32+(j-1)*578
  rect(x,134,x+558,657,col="white",border=NA)
  tx(x+18,622,c("Early follow-up (time=2) vs baseline","Day 7 vs baseline")[j],1.23,bold=TRUE)
  tx(x+534,621,sprintf("%s cells",format(unique(v$N)[j],big.mark=",")),.91,mid,1)
  for(k in 1:4) tx(x+c(18,152,252,533)[k],573,c("Cell type","Study","ADT","Min. edits")[k],.92,mid,as.numeric(k!=1))
  map <- function(t) x+349+t*8
  segments(map(0),171,map(0),550,col="#9FB2C1",lty=2)
  for (i in 1:8) {
    z <- v[(j-1)*8+i,]
    y <- 529-(i-1)*48
    col <- if(is.finite(z$minimum))rust else teal
    segments(x+17,y-23,x+538,y-23,col=line)
    tx(x+18,y,z$target,.97,bold=TRUE)
    tx(x+152,y,sprintf("%+.2f",z$author*100),.97,ink,1)
    tx(x+252,y,sprintf("%+.2f",z$ADT*100),.97,mid,1)
    segments(map(z$lower*100),y,map(z$upper*100),y,col=col,lwd=4,lend=1)
    points(map(z$author*100),y,pch=21,bg=col,col="white",cex=1.03)
    tx(x+532,y,if(is.finite(z$minimum))sprintf("%d",z$minimum) else "No reversal",.95,col,1,TRUE)
  }
  for(t in c(-8,0,8))tx(map(t),149,t,.77,mid,.5)
}
tx(42,101,"Dots show the published estimates. Lines span all possible differences when disputed labels can change independently for each target.",.93,mid)
tx(42,59,"No reversal applies only to these label choices. The ADT model uses leave-one-donor-out predictions. Lines show sensitivity bounds.",.93,mid)
dev.off()
start_plot("DC_day7",750)
tx(42,710,"scAnnoCheck     /     GSE164378     /     Dendritic cells (DC)     /     Day 7 vs baseline",1,teal,bold=TRUE)
tx(40,654,"Changing 84 disputed labels can reverse the 0.19-point DC increase",1.58,bold=TRUE)
tx(42,603,"The two methods disagree on DC membership for 597 of 107,419 cells. Both panels show day 7 minus baseline in percentage points.",.97,mid)
rect(36,172,1164,564,col="white",border=NA)
tx(60,524,"A    Bounds as the edit budget increases",1.14,bold=TRUE)
tx(650,524,"B    Paired differences by donor",1.14,bold=TRUE)
z <- subset(b,visit==7 & target=="DC")
px <- function(k) 112+k*0.78
py <- function(y) 324+y*216
for (i in -2:3) {
  y <- py(i*.2)
  segments(112,y,580,y,col=line)
  tx(97,y,sprintf("%.1f",i*.2),.84,mid,1)
}
xx <- px(z$budget)
polygon(c(xx,rev(xx)),py(c(z$lower,rev(z$upper))*100),col="#CDEDE7",border=NA)
segments(112,324,580,324,col=mid)
for (u in list(z$lower,z$upper)) lines(xx,py(u*100),col=teal,lwd=2.2)
segments(px(84),py(-.4),px(84),py(0),col=rust,lty=2,lwd=2)
points(px(84),324,col=rust,pch=16,cex=1.3)
tx(px(84)+12,265,"84 edits",1,rust,bold=TRUE)
for(i in seq(0,600,100)) tx(px(i),216,i,.84,mid,.5)
tx(343,188,"Maximum number of label changes",.92,mid,.5)
z <- subset(p,visit==7 & target=="DC")
yy <- function(y) 355+y*119
for(i in -2:2) {
  y <- yy(i*.5)
  segments(709,y,1132,y,col=if(i==0)mid else line)
  tx(696,y,sprintf("%.1f",i*.5),.84,mid,1)
}
ux <- 731+seq(0,7)*54
segments(ux-4,yy(z$author*100),ux+4,yy(z$ADT*100),col="#9DAEBA",lwd=2)
points(ux-4,yy(z$author*100),pch=16,col=blue,cex=1.1)
points(ux+4,yy(z$ADT*100),pch=17,col=rust,cex=1.1)
for(i in 1:8) tx(ux[i],215,z$donor[i],.87,mid,.5)
points(792,188,pch=16,col=blue)
tx(807,188,"Study",.91,blue)
points(937,188,pch=17,col=rust)
tx(952,188,"ADT model",.91,rust)
tx(42,127,"Switching whole samples requires at least 95 DC changes. Of 65,536 sample combinations, 7,591 reverse the sign.",0.95,ink,bold=TRUE)
tx(42,78,"Donors P3, P4 and P5 change direction between methods. The combination counts test the bounds and do not estimate probabilities.",.95,mid)
dev.off()

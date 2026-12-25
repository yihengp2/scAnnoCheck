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
tx(42,797,"scAnnoCheck     /     GSE164378     •     3′ CITE-seq                                      8 位供者    /    161,764 个细胞",.98,teal,bold=TRUE)
tx(40,741,"两套注释的变化方向一致，逐个改动分歧标签时有 7 项可反向",1.62,bold=TRUE)
tx(42,696,"每位供者等权。差异为随访减基线，单位为百分点。只允许在作者标签与蛋白模型预测之间切换。",1,mid)
for (j in 1:2) {
  x <- 32+(j-1)*578
  rect(x,134,x+558,657,col="white",border=NA)
  tx(x+18,622,c("早期随访（time=2）− 基线","第 7 天  −  基线")[j],1.23,bold=TRUE)
  tx(x+534,621,sprintf("%s 个细胞",format(unique(v$N)[j],big.mark=",")),.91,mid,1)
  for(k in 1:4) tx(x+c(18,152,252,533)[k],573,c("细胞类型","作者","蛋白模型","最少改动")[k],.92,mid,as.numeric(k!=1))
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
    tx(x+532,y,if(is.finite(z$minimum))sprintf("%d 个",z$minimum) else "无法反向",.95,col,1,TRUE)
  }
  for(t in c(-8,0,8))tx(map(t),149,t,.77,mid,.5)
}
tx(42,101,"线段为全部相关分歧标签可改时的差异范围，圆点为作者注释。最少改动按单个细胞计，各细胞类型分别求解。",.93,mid)
tx(42,59,"“无法反向”仅适用于这两套标签定义的候选范围。区间不表示抽样置信度，蛋白模型使用留一供者预测。",.93,mid)
dev.off()
start_plot("DC_day7",750)
tx(42,710,"scAnnoCheck     /     GSE164378      •      DC      /      第 7 天与基线配对",1,teal,bold=TRUE)
tx(40,654,"DC 比例平均升高 0.19 个百分点，改动 84 个分歧标签即可反向",1.58,bold=TRUE)
tx(42,603,"两个时间点共 107,419 个细胞，其中 597 个细胞的 DC 归属有分歧。以下两图的纵轴均为比例差（百分点）。",.97,mid)
rect(36,172,1164,564,col="white",border=NA)
tx(60,524,"A    允许逐个修改分歧标签",1.14,bold=TRUE)
tx(650,524,"B    每位供者的配对差异",1.14,bold=TRUE)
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
tx(px(84)+12,293,"84 个",1,rust,bold=TRUE)
for(i in seq(0,600,100)) tx(px(i),216,i,.84,mid,.5)
tx(343,188,"允许改动的标签数",.92,mid,.5)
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
tx(807,188,"作者注释",.91,blue)
points(937,188,pch=17,col=rust)
tx(952,188,"蛋白模型",.91,rust)
tx(42,127,"若每份样本必须整批切换注释，最少需改变 95 个 DC 归属。65,536 种组合中有 7,591 种可使差异反向。",1.01,ink,bold=TRUE)
tx(42,78,"P3、P4、P5 的配对差异随注释方法改变方向。组合数用于检验边界，不代表这些方案发生的概率。",.95,mid)
dev.off()


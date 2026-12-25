# Rerun with run.R.
draw_validation <- function() {
  fam <- Sys.getenv("SC_FONT","sans")
  ink <- "#142E46"; muted <- "#50687A"; teal <- "#00776F"; coral <- "#C54A22"
  grid <- "#DAE3E8"; bg <- "#F6F9FA"
  par(mar=rep(0,4),family=fam,fg=ink,xaxs="i",yaxs="i",xpd=NA)
  plot.new(); plot.window(c(0,1200),c(0,830))
  txt <- function(x,y,s,sz=1,col=ink,bold=FALSE,a=0)
    text(x,y,s,adj=c(a,0.5),cex=sz,col=col,font=if(bold)2 else 1)
  txt(42,793,"scAnnoCheck     /     Simulation study                         Equal sample weights",0.94,teal,TRUE)
  txt(40,742,"How many label changes would erase the observed difference?",1.60,ink,TRUE)
  x <- demo$x; z <- curve_data
  txt(42,698,sprintf("First cohort   /   10 donors per group   /   %s cells   /   Observed difference %+.2f pp   /   True sample difference %+.2f pp",
                      format(x$total,big.mark=","),100*x$effect,100*demo$results$truth[1]),1.01,muted)
  rect(38,268,1162,664,col="white",border=NA)
  txt(62,633,"A    Attainable differences",1.16,ink,TRUE)
  txt(62,598,"Case minus control (percentage points)",0.91,muted)
  xx <- function(v) 112+v*77
  yy <- function(v) 412+v*7.35
  for (v in seq(-10,20,5)) {
    segments(112,yy(v),728,yy(v),col=grid)
    txt(96,yy(v),v,0.89,muted,a=1)
  }
  u <- xx(z$fraction*100)
  polygon(c(u,rev(u)),yy(100*c(z$lower,rev(z$upper))),col="#D5F0EB",border=NA)
  segments(112,yy(0),728,yy(0),col=ink,lwd=1.2)
  lines(u,yy(100*z$upper),lwd=2.3,col=teal)
  lines(u,yy(100*z$lower),lwd=2.3,col=teal)
  segments(112,yy(100*demo$results$truth[1]),728,yy(100*demo$results$truth[1]),lty=2,col="#4264A2",lwd=1.8)
  k <- xx(x$fraction*100)
  segments(k,yy(-10),k,yy(0),col=coral,lty=3,lwd=2)
  points(k,yy(0),pch=21,bg=coral,col="white",cex=1.6)
  txt(k-9,yy(-3),sprintf("%.2f%%",100*x$fraction),1,coral,TRUE,1)
  for (v in 0:8) txt(xx(v),318,paste0(v,"%"),0.86,muted,a=0.5)
  txt(420,290,"Edit budget as a percentage of all cells",0.92,muted,a=0.5)
  segments(764,298,764,633,col=grid)
  txt(802,611,"Minimum changes",1.05,ink,TRUE)
  txt(800,557,sprintf("%d labels",x$minimum),2.05,coral,TRUE)
  txt(802,505,sprintf("%.2f%% of all cells",100*x$fraction),1,ink)
  txt(802,470,sprintf("At %d edits, the difference stays positive.",x$minimum-1),1,ink)
  txt(802,435,"One more edit can reverse the sign.",1,ink)
  rect(802,378,836,392,col="#D5F0EB",border=teal)
  txt(850,385,"Bounds at each budget",0.95,muted)
  segments(802,348,836,348,col="#4264A2",lty=2,lwd=2)
  txt(850,348,"True sample difference",0.95,muted)
  txt(802,309,"Shading shows sensitivity bounds.",0.89,muted)
  txt(42,235,"B    Share of 500 cohorts whose bounds contain the true sample difference",1.15,ink,TRUE)
  o <- out[match(c("Unrestricted","Eligible","Quarter budget","Missing candidates"),out$scenario),]
  for(i in 1:4) {
    left <- 42+282*(i-1)
    col <- if(i<=2) teal else coral
    txt(left,192,c("All cells eligible","All errors eligible","Quarter budget","Most errors excluded")[i],0.95,ink)
    txt(left,146,sprintf("%.1f%%",o$covered[i]*100),1.65,col,TRUE)
    rect(left,109,left+246,118,col=grid,border=NA)
    if (o$covered[i]>0) rect(left,109,left+246*o$covered[i],118,col=col,border=NA)
    txt(left,82,sprintf("Mean width  %.2f pp",o$width_pp[i]),0.89,muted)
  }
  segments(42,58,1152,58,col=grid)
  txt(42,30,"Budgets equal the error count except in scenario 3. Scenario 4 allows edits to about 20% of incorrect and 0.5% of correct labels.",0.86,muted)
}
png("results/validation.png",width=2400,height=1660,res=180,pointsize=12,type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"),bg="#F6F9FA")
draw_validation()
dev.off()
png("results/sensitivity.png",width=1500,height=950,res=150)
plot(demo$x,max_budget=max(curve_data$budget),main="Sensitivity to annotation changes")
dev.off()

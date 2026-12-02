# 13_qq: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    q<-lf("associations.tsv.gz")
    p<-sort(q$p_gc[q$environment==env & is.finite(q$p_gc)])
    x<--log10(ppoints(length(p))); y<--log10(pmax(p,1e-300))
    plot(x,y,pch=16,cex=.6,col=palette[1],xlab="Expected -log10 P",ylab="Observed -log10 P")
    abline(0,1,col=grey,lty=2); ttl(paste("LFMM2 Q–Q:",env))
  }

# 15_paired: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    a <- extread("lfmm_paired",paste0(env,".tsv.gz"))
    if (is.null(a)) { blank("Single vs joint LFMM2","Requires the extended LFMM2 branch"); return() }
    a<-a[a$joint_k==a$single_k,]
    plot(a$joint_beta,a$single_beta,pch=16,cex=.5,col=adjustcolor(palette[1],.6),xlab="Joint standardized beta",ylab="Single standardized beta")
    abline(h=0,v=0,col=light); abline(0,1,lty=2,col=grey); ttl(paste("Matched effects:",env))
  }

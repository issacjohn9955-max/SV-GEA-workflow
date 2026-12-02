# 07_correlation: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    m<-cor(d[cfg$environments]); n<-ncol(m); par(mar=c(3.3,3.6,2,.5))
    image(seq_len(n),seq_len(n),m,zlim=c(-1,1),axes=FALSE,xlab="",ylab="",
          col=colorRampPalette(c("#287E8E","white","#B45769"))(101))
    axis(1,seq_len(n),colnames(m));axis(2,seq_len(n),colnames(m))
    for(i in 1:n) for(j in 1:n) text(i,j,sprintf("%.2f",m[i,j]),cex=.66,col=ink)
    ttl("Pearson correlation by climate group")
  }

# 02_categories: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    par(mar=c(2.8,11,2,.8))
    q <- rev(counts)
    k <- barplot(q,horiz=TRUE,las=1,col=rep(palette,length.out=length(q)),border=NA,xlim=c(0,max(q)*1.20),cex.names=.67,xlab="Individuals")
    text(q,k,q,pos=4,cex=.72,col=ink); ttl("Breeds by presentation category")
  }

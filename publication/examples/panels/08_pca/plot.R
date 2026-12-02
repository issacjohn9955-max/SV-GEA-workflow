# 08_pca: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    g <- d[[env]][match(s$group,d$id)]
    col <- colorRampPalette(c("#183A6C","#2C8E9F","#FDB449"))(20)
    ci <- cut(g,breaks=20,labels=FALSE)
    plot(s$PC1,s$PC2,pch=16,cex=.52,col=adjustcolor(col[ci],alpha.f=.60),xlab="SV PC1",ylab="SV PC2")
    legend("topright",legend=c(paste("High",env),paste("Low",env)),pch=16,col=col[c(20,1)],bty="n",cex=.7); ttl("Individual SV structure")
  }

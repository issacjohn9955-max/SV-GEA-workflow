plot_selected <- function(tab,style,lollipop,subtitle) {
  scale_plot()
  par(mar=c(4.1,10.0,if(style=="ppt") 4.2 else 3.25,2.7),mgp=c(2.35,.65,0))
  d <- tab[order(tab$sample_count),]
  y <- seq_len(nrow(d))
  lim <- max(d$sample_count)*1.25
  plot(NA,xlim=c(0,lim),ylim=c(.4,length(y)+.65),axes=FALSE,xlab="Individuals",ylab="",xaxs="i")
  ticks <- pretty(c(0,max(d$sample_count)),5)
  abline(v=ticks,col="#E4EBF2",lwd=.75)
  axis(1,at=ticks)
  axis(2,at=y,labels=d$English_name,tick=FALSE,cex.axis=1.03,col.axis=ink)
  if(lollipop) {
    segments(0,y,d$sample_count,y,col="#77A1CB",lwd=2.6)
    points(d$sample_count,y,pch=21,bg=palette["Selected breeds"],col="white",cex=1.85,lwd=.8)
  } else rect(0,y-.27,d$sample_count,y+.27,col=palette["Selected breeds"],border=NA)
  text(d$sample_count,y,d$sample_count,pos=4,offset=.55,font=2,col=ink)
  title(if(style=="ppt") "Sample composition of selected chicken breeds" else "Selected breeds",
        adj=0,cex.main=1.18,col.main=ink)
  mtext(sprintf("%s  |  %s selected individuals",subtitle,sum(d$sample_count)),3,adj=0,
        line=.02,cex=.72,col=muted)
}

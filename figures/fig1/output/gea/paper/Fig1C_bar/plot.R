plot_population_bar <- function(tab,style,subtitle) {
  scale_plot()
  par(mar=c(4.1,13,3.3,2.4),mgp=c(2.3,.65,0))
  d <- subset(tab,population_category!="Selected breeds")
  d <- d[order(d$population_category!="Chinese indigenous",-d$sample_count),]
  d <- d[rev(seq_len(nrow(d))),]
  y <- seq_len(nrow(d))
  plot(NA,xlim=c(0,max(d$sample_count)*1.16),ylim=c(.5,max(y)+.55),xaxs="i",axes=FALSE,
       xlab="Individuals",ylab="")
  ticks <- pretty(c(0,max(d$sample_count)),5)
  abline(v=ticks,col="#E3EBEF",lwd=.75)
  axis(1,at=ticks)
  axis(2,y,d$geographic_region,tick=FALSE,col.axis=ink,cex.axis=.88)
  rect(0,y-.28,d$sample_count,y+.28,col=palette[d$population_category],border=NA)
  text(d$sample_count,y,d$sample_count,pos=4,font=2,col=ink,cex=.88)
  title(if(style=="ppt") "Population composition of indigenous chickens and other groups" else
    "Indigenous chickens and other groups",adj=0,cex.main=1.07,col.main=ink)
  mtext(sprintf("%s  |  %s shown here",subtitle,sum(d$sample_count)),3,adj=0,line=.02,cex=.65,col=muted)
}
wedge <- function(a,b,inner,outer,col) {
  theta <- seq(a,b,length.out=max(8,ceiling((b-a)*90)))
  polygon(c(outer*cos(theta),inner*cos(rev(theta))),
          c(outer*sin(theta),inner*sin(rev(theta))),col=col,border="white",lwd=.55)
}
plot_population_ring <- function(breeds,style,subtitle,output) {
  scale_plot()
  par(mar=c(1.4,1.4,3.2,1.2))
  d <- subset(breeds,population_category!="Selected breeds")
  d <- d[order(d$population_category,d$geographic_region,-d$sample_count,d$English_name),]
  d$id <- seq_len(nrow(d))
  total <- sum(d$sample_count)
  angle <- 2*pi*c(0,cumsum(d$sample_count))/total
  regions <- unique(d$geographic_region)
  colors <- setNames(hcl.colors(length(regions),"Dark 3"),regions)
  colors["Junglefowl taxa"] <- palette["Junglefowl taxa"]
  colors["Japanese domestic breed"] <- palette["Other domestic breeds"]
  plot.new()
  plot.window(c(-1.2,2.46),c(-1.15,1.18),asp=1)
  for(i in seq_len(nrow(d))) {
    col <- colors[d$geographic_region[i]]
    wedge(angle[i],angle[i+1],.72,.99,adjustcolor(col,alpha.f=c(.76,.55,.68,.48)[(i-1)%%4+1]))
    m <- mean(angle[i+c(0,1)])
    if(d$sample_count[i]>=12L) text(1.065*cos(m),1.065*sin(m),i,cex=.51,col=ink)
  }
  for(i in seq_along(regions)) {
    region <- regions[i]
    which_region <- which(d$geographic_region==region)
    wedge(angle[min(which_region)],angle[max(which_region)+1],.45,.71,colors[region])
    yp <- .88-(i-1)*.16
    rect(1.23,yp-.035,1.32,yp+.035,col=colors[region],border=NA)
    text(1.38,yp,sprintf("%s  %s",region,sum(d$sample_count[which_region])),adj=0,cex=.69,col=ink)
  }
  text(0,.08,format(total,big.mark=","),font=2,cex=1.5,col=ink)
  text(0,-.11,"individuals",cex=.72,col=muted)
  title(if(style=="ppt") "Population composition by region and breed" else "Population composition",
        adj=0,col.main=ink)
  mtext(paste(subtitle,"|  Outer-ring index in breed_index.tsv"),3,adj=0,line=.02,cex=.67,col=muted)
  d$start_degrees <- angle[-length(angle)] * 180 / pi
  d$end_degrees <- angle[-1L] * 180 / pi
  write_tsv(d,file.path(output,"breed_index.tsv"))
}

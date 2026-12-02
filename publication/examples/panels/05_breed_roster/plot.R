# 05_breed_roster: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    par(mar=c(.4,.1,2,.1)); plot.new(); ttl("Map key and breed counts")
    plot.window(c(0,1),c(0,1))
    nc<-3; nr<-ceiling(nrow(roster)/nc)
    for(i in seq_len(nrow(roster))) {
      xx<-.012+((i-1)%/%nr)/nc; yy<-.97-((i-1)%%nr)*.94/nr
      text(xx,yy,sprintf("%02d  %s · %s",roster$id[i],roster$breed[i],roster$sample[i]),adj=0,cex=.57,col=ink)
    }
  }

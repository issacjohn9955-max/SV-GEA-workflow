# 18_rda_load: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    a<-ra("axes.tsv"); statbar(a$q,a$axis,"Within-model BH q"); abline(h=threshold,lty=2,col=palette[4]);ttl("RDA axis gate")
  }

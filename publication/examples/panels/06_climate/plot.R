# 06_climate: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    boxplot(scale(d[cfg$environments]),col=palette[1],border=ink,ylab="Standardized group value",las=1)
    abline(h=0,col=grey,lty=2); ttl("Climate across representative locations")
  }

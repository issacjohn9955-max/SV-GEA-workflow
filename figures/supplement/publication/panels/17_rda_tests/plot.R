# 17_rda_tests: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    v<-vapply(c(3,5,10),function(k) tab(file.path(run,paste0("rda_pc",k),"global.tsv"))$global_p,0)
    statbar(v,c("PC3","PC5","PC10"),"Global permutation P");abline(h=threshold,lty=2,col=palette[4]); ttl("Overall RDA tests")
  }

# 20_ml: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    a<-tab(file.path(run,"ml/metrics.tsv"));a<-a[a$environment==env,]
    statbar(a$mae,c("Mean","Geography","SV","Geo + SV")[match(a$model,c("mean","geography","sv","geography_sv"))],"Held-out MAE")
    ttl(paste("Kernel ridge:",env))
  }

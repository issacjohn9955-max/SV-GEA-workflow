# 23_forest: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    a<-extread("random_forest","metrics.tsv")
    if(is.null(a)) { blank("Random forest benchmark","Enable --forest in the extension runner"); return() }
    a<-a[a$environment==env,]; statbar(a$mae,c("Geography","Geo + SV","SV")[match(a$model,c("geography","geography_sv","sv"))],"Held-out MAE")
    ttl(paste("Random forest:",env))
  }

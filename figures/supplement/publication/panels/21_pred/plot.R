# 21_pred: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    a<-tab(file.path(run,"ml/predictions.tsv"));a<-a[a$environment==env & a$model=="geography_sv",]
    plot(a$truth,a$prediction,pch=16,col=palette[1],cex=.65,xlab="Observed",ylab="Held-out prediction",asp=1)
    abline(0,1,lty=2,col=grey);ttl(paste("Out-of-block prediction:",env))
  }

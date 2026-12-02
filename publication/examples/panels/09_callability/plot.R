# 09_callability: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    q <- tab(file.path(run,"prepared/marker_catalog.tsv.gz"))
    statbar(c(nrow(q),sum(as.logical(q$pca_variable)),sum(as.logical(q$lfmm_complete_variable)),sum(as.logical(q$rda_complete_group_variable))),
            c("Input","PCA","LFMM2","RDA"),"ALT columns"); ttl("Allele eligibility")
  }

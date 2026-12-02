# 12_lfmm: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() scan(lf("associations.tsv.gz"),"p_gc","LFMM2")

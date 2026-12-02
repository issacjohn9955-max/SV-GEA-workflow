# 11_rank: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() scan(tab(file.path(run,paste0("partial_pc",pc),"associations.tsv.gz")),"p","Partial rank")

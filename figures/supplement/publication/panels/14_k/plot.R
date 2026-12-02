# 14_k: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    v <- extread("lfmm_paired",paste0(env,".tsv.gz"))
    if (is.null(v)) { blank("K sensitivity","Requires the extended LFMM2 branch"); return() }
    n <- tapply(v$joint_q<threshold,v$joint_k,sum,na.rm=TRUE)
    statbar(as.vector(n),names(n),"Discoveries"); ttl(paste("Joint LFMM2 K:",env))
  }

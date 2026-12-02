# 19_support: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    a<-extread("association_sensitivity","evidence_counts.tsv")
    if(is.null(a)) { blank("Cross-method denominator","Requires association sensitivity output"); return() }
    z<-as.matrix(a[c("partial_tested","lfmm_tested","both_tested")])
    h<-barplot(t(z),beside=TRUE,names.arg=a$environment,col=palette[1:3],border=NA,ylab="Tested ALT columns")
    legend("bottomleft",c("Partial rank","LFMM2","Both"),fill=palette[1:3],cex=.64,bg="white",box.col=light)
    ttl("Association testable denominators")
  }

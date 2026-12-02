# 16_rda: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    a<-ra("site_scores.tsv"); b<-ra("environment_arrows.tsv"); b<-b[b$term %in% cfg$environments,]
    plot(a$RDA1,a$RDA2,pch=16,cex=.65,col=palette[1],xlab="RDA1",ylab="RDA2")
    f <- .65*min(diff(range(a$RDA1))/max(diff(range(b$RDA1)),1e-6),diff(range(a$RDA2))/max(diff(range(b$RDA2)),1e-6))
    arrows(0,0,f*b$RDA1,f*b$RDA2,length=.08,col=palette[4]); text(f*b$RDA1,f*b$RDA2,b$term,pos=3,cex=.69,col=ink)
    ttl("Partial RDA ordination")
  }

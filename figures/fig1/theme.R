ink <- "#243648"
muted <- "#52677A"
palette <- c("Chinese indigenous"="#197D78","Selected breeds"="#3D6EA8",
             "Junglefowl taxa"="#985895","Other domestic breeds"="#D28B35")
alpha_label <- function(tag) mtext(tag,side=3,adj=0,line=.6,font=2,cex=1.08,col=ink)
cohort_note <- function(d,cohort) sprintf("%s cohort  |  n = %s%s",
  if(cohort=="qc") "Genotype QC" else "Frozen GEA",
  format(nrow(d),big.mark=","),
  if(any(d$point_status!="Mapped")) sprintf("  |  %s without mapped coordinates",sum(d$point_status!="Mapped")) else "")
scale_plot <- function() par(family="sans",fg=ink,col.axis=muted,col.lab=ink,bg="white",las=1,tcl=-.25)

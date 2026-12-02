appearance <- jsonlite::read_json(file.path(root,"figures/shared/appearance.json"))
ink <- appearance$ink
muted <- appearance$muted
palette <- unlist(appearance$population)
alpha_label <- function(tag) mtext(tag,side=3,adj=0,line=.6,font=2,cex=1.08,col=ink)
cohort_note <- function(d,cohort) sprintf("%s cohort  |  n = %s%s",
  if(cohort=="qc") "Genotype QC" else "Frozen GEA",
  format(nrow(d),big.mark=","),
  if(any(d$point_status!="Mapped")) sprintf("  |  %s without mapped coordinates",sum(d$point_status!="Mapped")) else "")
scale_plot <- function() par(family=appearance$r_font,fg=ink,col.axis=muted,col.lab=ink,bg="white",las=1,tcl=-.25)

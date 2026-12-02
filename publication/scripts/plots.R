# English scientific plotting panels. Uses base graphics and Natural Earth.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(3L,4L))
run <- args[1]; ext <- args[2]; out <- args[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
tab <- function(path,...) read.delim(path,check.names=FALSE,stringsAsFactors=FALSE,...)
pilot <- if (nzchar(Sys.getenv("SV_FIGURE_COHORT"))) Sys.getenv("SV_FIGURE_COHORT") else "final_panel_pilot"
cohort <- tab(file.path(pilot,"environment_audit/retained_sample_alignment.tsv"))
dictionary <- tab("publication/inputs/breed_names.tsv")
if (anyDuplicated(dictionary$registry_name)) stop("Duplicate breed translation.")
cohort$breed <- dictionary$english_name[match(cohort$display_breed,dictionary$registry_name)]
cohort$class <- dictionary$category[match(cohort$display_breed,dictionary$registry_name)]
coded <- grepl("^[A-Za-z]+（",cohort$display_breed)
if (any(is.na(cohort$breed) & !coded)) stop("Add new breeds to the breed dictionary.")
cohort$breed[coded] <- sub("（.*","",cohort$display_breed[coded])
cohort$class[coded] <- "Coded registry lines"
d <- tab(file.path(run,"prepared/group_design.tsv"))
s <- tab(file.path(run,"prepared/individual_design.tsv"))
cfg <- jsonlite::fromJSON(file.path(run,"prepared/settings.json"))
threshold <- cfg$alpha
pc <- as.integer(Sys.getenv("SV_FIGURE_PC","3"))
if (file.exists(file.path(ext,"fingerprint.json"))) {
  if (jsonlite::fromJSON(file.path(ext,"fingerprint.json"))$pc != pc) stop("Use matching PC for extended results and figures.")
}
env <- Sys.getenv("SV_FIGURE_ENVIRONMENT","bio3")
stopifnot(pc %in% c(3,5,10),env %in% cfg$environments)
lf <- function(name) tab(file.path(run,paste0("lfmm_pc",pc),name))
ra <- function(name) tab(file.path(run,paste0("rda_pc",pc),name))
registry <- tab("publication/scripts/panel_registry.tsv")
palette <- c("#287E8E","#E09F4A","#486897","#B45769","#69906B","#8D75B2","#8E6B57")
ink <- "#15283E"; grey <- "#687B8F"; light <- "#DFE8EF"
base <- function() par(mar=c(3.3,3.7,2.0,.9),mgp=c(2.0,.55,0),tcl=-.2,las=1,
                        col.axis=grey,col.lab=ink,fg=grey,cex=.83,family="sans")
ttl <- function(x) title(main=x,adj=0,col.main=ink,cex.main=1.12,line=.65)
blank <- function(title,detail) { plot.new(); title(main=title,col.main=ink); text(.5,.5,detail,col=grey) }
extread <- function(...) {
  path <- file.path(ext,...)
  if (file.exists(path)) tab(path) else NULL
}
strip <- function(x,envs) x[match(envs,x$environment),]
draw_geo <- function(china=FALSE, blocks=FALSE) {
  par(mar=c(2.5,2.8,2,.25))
  limx <- if (china) c(72,137) else c(-180,180)
  limy <- if (china) c(15,55) else c(-49,69)
  plot(NA,xlim=limx,ylim=limy,xlab="Longitude",ylab="Latitude",xaxs="i",yaxs="i",asp=if(china) 1 else NA)
  map <- jsonlite::fromJSON("figures/shared/assets/world_countries_110m.geojson",simplifyVector=FALSE)$features
  ring <- function(coords) {
    a <- do.call(rbind,lapply(coords,unlist))
    polygon(a[,1],a[,2],col="#EDF2F6",border="#A5B4C2",lwd=.36)
  }
  for (feature in map) {
    geom <- feature$geometry
    if (geom$type=="Polygon") ring(geom$coordinates[[1]])
    if (geom$type=="MultiPolygon") for (p in geom$coordinates) ring(p[[1]])
  }
  if (blocks) {
    cols <- palette[as.integer(factor(d$block)) %% length(palette)+1L]
    points(d$lon,d$lat,pch=21,bg=cols,col="white",cex=.75+sqrt(d$n_individuals)/6)
    ttl("Spatial holdouts"); return(invisible(NULL))
  }
  z <- cohort[is.finite(cohort$lon)&is.finite(cohort$lat),]
  loc <- unique(z[c("breed","lon","lat")])
  if (china) loc <- loc[loc$lon>72 & loc$lon<137 & loc$lat>15 & loc$lat<55,]
  global <- aggregate(breed~lon+lat,loc,function(b) paste(sort(unique(b)),collapse=" / "))
  points(global$lon,global$lat,pch=21,bg=palette[1],col="white",cex=1.08)
  if (china) {
    ids <- sort(unique(cohort$breed)); names(ids)<-seq_along(ids)
    global$short <- vapply(strsplit(global$breed," / ",fixed=TRUE),function(b)
      paste(match(b,ids),collapse="/"),"")
    text(global$lon,global$lat,global$short,pos=3,cex=.47,col=ink,offset=.23)
  } else {
    far <- with(global,lon<68 | lon>142 | lat<12)
    selected <- global[far,]
    selected <- selected[order(selected$lat,decreasing=TRUE),]
    if (nrow(selected)) {
      yy <- seq(56,-38,length.out=nrow(selected))
      xx <- ifelse(selected$lon<0,-142,11)
      lbl <- vapply(strsplit(selected$breed," / ",fixed=TRUE),function(b)
        paste(match(b,sort(unique(cohort$breed))),collapse="/"),"")
      segments(selected$lon,selected$lat,xx,yy,col=grey,lwd=.35)
      text(xx,yy,lbl,cex=.62,col=ink,pos=4,offset=.2)
    }
    text(101,54,"East Asia: see China detail",cex=.63,col=ink)
  }
  ttl(if(china) "China and nearby proxy points" else "World climate proxy points")
}
counts <- sort(table(cohort$class),decreasing=TRUE)
roster <- aggregate(sample~breed+class, cohort, length)
roster <- roster[order(roster$breed),]
roster$id <- seq_len(nrow(roster))
statbar <- function(z,key,ylab="") {
  names(z)<-key
  y <- barplot(z,col=palette[1],border=NA,ylab=ylab,las=2,cex.names=.76,ylim=c(0,max(z,1)*1.18))
  text(y,z,format(z,trim=TRUE),pos=3,cex=.68,col=ink)
}
scan <- function(z,p,main) {
  z <- z[z$environment==env,]
  markers <- tab(file.path(run,"prepared/marker_catalog.tsv.gz"))
  markers <- markers[match(z$locus,markers$locus),]
  h <- -log10(pmax(z[[p]],1e-300))
  x <- if (length(unique(markers$chrom))==1) as.numeric(markers$position)/1e6 else seq_len(nrow(z))
  plot(x,h,pch=16,cex=.42,col=palette[1],xlab=if(length(unique(markers$chrom))==1) "Position (Mb)" else "Allele catalogue index",
       ylab=if(p=="p_gc") "-log10 calibrated P" else "-log10 nominal P")
  selected <- !is.na(z$q)&z$q<threshold
  points(x[selected],h[selected],pch=16,col=palette[4],cex=.73)
  ttl(paste(main,env))
}
panel_source <- function(id) file.path("figures/supplement/publication/panels",id,"plot.R")

draw <- function(id) {
    base()
    plot_env <- new.env(parent=environment(draw))
    sys.source(panel_source(id),envir=plot_env)
    plot_env$draw_panel()
}
formats <- c("png","svg","pdf")
output <- function(id, width, height, draw_fn) {
  for (extn in formats) {
    folder <- file.path(out,id)
    dir.create(folder,recursive=TRUE,showWarnings=FALSE)
    path <- file.path(folder,paste0(id,".",extn))
    switch(extn,png=png(path,width=width,height=height,units="in",res=145,type="cairo"),
           svg=svg(path,width=width,height=height),pdf=cairo_pdf(path,width=width,height=height))
    tryCatch(draw_fn(),finally=dev.off())
  }
}
{
  selected <- if(length(args)==4L) args[4] else registry$id
  if (!all(selected %in% registry$id)) stop("Unknown panel: ",selected)
  for (id in selected) {
    size <- if(id=="05_breed_roster") c(12,8) else if(id %in% c("03_world","04_china","22_blocks")) c(9.4,5.7) else c(6.8,4.1)
    output(id,size[1],size[2],function() draw(id))
    folder <- file.path(out,id)
    if (!identical(normalizePath(folder),normalizePath(dirname(panel_source(id)))))
      if (!file.copy(panel_source(id),file.path(folder,"plot.R"),overwrite=TRUE)) stop("Cannot copy plot.R.")

  }
  write.table(roster,file.path(out,"breed_roster.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  labels <- aggregate(sample~display_breed+breed+class,cohort,length)
  labels$id <- roster$id[match(labels$breed,roster$breed)]
  write.table(labels,file.path(out,"breed_registry.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  write.table(as.data.frame(counts),file.path(out,"category_counts.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  coords <- cohort[is.finite(cohort$lon)&is.finite(cohort$lat),]
  point <- aggregate(sample~breed+class+lon+lat,coords,length)
  point$id<-roster$id[match(point$breed,roster$breed)]
  write.table(point,file.path(out,"map_key.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
}

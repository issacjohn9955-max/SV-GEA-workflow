# Named atlas: every mapped breed/proxy pair is shown in one non-overlapping extent.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(2L,3L))
d <- read.delim(args[1],check.names=FALSE)
dest <- args[2]
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
within <- with(d,lon >= 72 & lon <= 137 & lat >= 15 & lat <= 55)
extent <- ifelse(!within,1L,ifelse(d$lon<106,ifelse(d$lat<32,2L,3L),
                                   ifelse(d$lat<33,4L,5L)))
station <- jsonlite::fromJSON("figures/shared/assets/world_countries_110m.geojson",simplifyVector=FALSE)$features
titles <- c("Global proxy locations outside the regional inset","Southwest regional detail",
            "Western and northwestern regional detail","Southern and eastern regional detail",
            "Northern and northeastern regional detail")
names <- c("01_global_named","02_southwest_named","03_west_named","04_east_south_named","05_north_named")
ink <- "#15283E"; line <- "#8DA0AE"
draw_atlas <- function(piece,i) {
  par(plt=if(i==1) c(.23,.77,.31,.72) else c(.29,.71,.14,.88),
      mgp=c(1.8,.5,0),tcl=-.15,las=1,col.axis=line,cex=.85)
  if (!nrow(piece)) {
    plot.new()
    title(main=titles[i],col.main=ink)
    text(.5,.5,"No audited proxy coordinates in this extent.")
    return(invisible(NULL))
  }
  expand <- function(x,b) range(x)+c(-b,b)
  xlim <- if(i==1) c(-170,158) else expand(piece$lon,2)
  ylim <- if(i==1) c(-40,61) else expand(piece$lat,1.6)
  plot(NA,xlim=xlim,ylim=ylim,xaxs="i",yaxs="i",asp=if(i==1) NA else 1,
       xlab="Longitude",ylab="",axes=FALSE)
  axis(1); box()
  ring <- function(coords) {
    xy<-do.call(rbind,lapply(coords,unlist))
    polygon(xy[,1],xy[,2],col="#EEF3F5",border="#B5C4CE",lwd=.38)
  }
  for (f in station) {
    if (f$geometry$type=="Polygon") ring(f$geometry$coordinates[[1]])
    if (f$geometry$type=="MultiPolygon") for (z in f$geometry$coordinates) ring(z[[1]])
  }
  a<-aggregate(breed~lon+lat,piece,function(z) paste(sort(unique(z)),collapse="\n"))
  u<-par("usr")
  a<-a[order(a$lon,a$lat),]
  halves <- list(seq_len(ceiling(nrow(a)/2)),setdiff(seq_len(nrow(a)),seq_len(ceiling(nrow(a)/2))))
  for(side in 1:2) {
    z <- a[halves[[side]],]
    if(!nrow(z)) next
    z<-z[order(z$lat,decreasing=TRUE),]
    block_lines <- lengths(strsplit(z$breed,"\n",fixed=TRUE))
    units <- cumsum(block_lines+0.7)-block_lines/2
    yy <- u[4]-diff(u[3:4])*(units-.25)/(max(units)+max(block_lines)/2)
    xx <- u[if(side==1) 1 else 2]+diff(u[1:2])*(if(side==1) -.024 else .024)
    segments(z$lon,z$lat,xx,yy,col=line,lwd=.4,xpd=NA)
    text(xx,yy,z$breed,adj=c(if(side==1) 1 else 0,.5),cex=.68,col=ink,xpd=NA)
  }
  points(a$lon,a$lat,pch=21,bg="#287E8E",col="white",cex=1.05)
  mtext(titles[i],3,outer=TRUE,line=-2.8,adj=.035,cex=1.35,font=2,col=ink)
  mtext(sprintf("%s named breed–proxy pairs across %s coordinates",nrow(piece),nrow(a)),
        1,outer=TRUE,line=-1.7,adj=.035,cex=.75,col="#536A7D")
}
selected <- if(length(args)==3L) match(args[3],names) else seq_along(names)
if (anyNA(selected)) stop("Unknown atlas figure: ",args[3])
for(i in selected) {
  slice <- d[extent==i,]
  folder <- file.path(dest,names[i])
  dir.create(folder,showWarnings=FALSE)
  source_file <- file.path("figures/supplement/publication/atlas",names[i],"plot.R")
  plot_env <- new.env()
  sys.source(source_file,envir=plot_env)
  if (!identical(normalizePath(folder),normalizePath(dirname(source_file))))
    if (!file.copy(source_file,file.path(folder,"plot.R"),overwrite=TRUE)) stop("Cannot copy plot.R.")
  for(ext in c("png","svg","pdf")) {
    destfile<-file.path(folder,paste(names[i],ext,sep="."))
    switch(ext,png=png(destfile,width=12,height=7.2,units="in",res=150,type="cairo"),
           svg=svg(destfile,width=12,height=7.2),pdf=cairo_pdf(destfile,width=12,height=7.2))
    tryCatch(plot_env$plot_atlas(slice),finally=dev.off())
  }
}
d$sheet<-names[extent]
write.table(d,file.path(dest,"named_atlas_index.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

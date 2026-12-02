# English scientific plotting panels. Uses base graphics and Natural Earth.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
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
  map <- jsonlite::fromJSON("figures/assets/world_countries_110m.geojson",simplifyVector=FALSE)$features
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
draw <- function(id) {
  base()
  switch(id,
  '01_cohort'={
    v <- c(nrow(cohort),sum(is.finite(cohort$bio3)),sum(cohort$pilot_status=="pilot_included"))
    statbar(v,c("GT-qualified","Climate matched","Common analysis"),"Individuals"); ttl("Cohort eligibility")
  },
  '02_categories'={
    par(mar=c(2.8,11,2,.8))
    q <- rev(counts)
    k <- barplot(q,horiz=TRUE,las=1,col=rep(palette,length.out=length(q)),border=NA,xlim=c(0,max(q)*1.20),cex.names=.67,xlab="Individuals")
    text(q,k,q,pos=4,cex=.72,col=ink); ttl("Breeds by presentation category")
  },
  '03_world'=draw_geo(),
  '04_china'=draw_geo(TRUE),
  '05_breed_roster'={
    par(mar=c(.4,.1,2,.1)); plot.new(); ttl("Map key and breed counts")
    plot.window(c(0,1),c(0,1))
    nc<-3; nr<-ceiling(nrow(roster)/nc)
    for(i in seq_len(nrow(roster))) {
      xx<-.012+((i-1)%/%nr)/nc; yy<-.97-((i-1)%%nr)*.94/nr
      text(xx,yy,sprintf("%02d  %s · %s",roster$id[i],roster$breed[i],roster$sample[i]),adj=0,cex=.57,col=ink)
    }
  },
  '06_climate'={
    boxplot(scale(d[cfg$environments]),col=palette[1],border=ink,ylab="Standardized group value",las=1)
    abline(h=0,col=grey,lty=2); ttl("Climate across representative locations")
  },
  '07_correlation'={
    m<-cor(d[cfg$environments]); n<-ncol(m); par(mar=c(3.3,3.6,2,.5))
    image(seq_len(n),seq_len(n),m,zlim=c(-1,1),axes=FALSE,xlab="",ylab="",
          col=colorRampPalette(c("#287E8E","white","#B45769"))(101))
    axis(1,seq_len(n),colnames(m));axis(2,seq_len(n),colnames(m))
    for(i in 1:n) for(j in 1:n) text(i,j,sprintf("%.2f",m[i,j]),cex=.66,col=ink)
    ttl("Pearson correlation by climate group")
  },
  '08_pca'={
    g <- d[[env]][match(s$group,d$id)]
    col <- colorRampPalette(c("#183A6C","#2C8E9F","#FDB449"))(20)
    ci <- cut(g,breaks=20,labels=FALSE)
    plot(s$PC1,s$PC2,pch=16,cex=.52,col=adjustcolor(col[ci],alpha.f=.60),xlab="SV PC1",ylab="SV PC2")
    legend("topright",legend=c(paste("High",env),paste("Low",env)),pch=16,col=col[c(20,1)],bty="n",cex=.7); ttl("Individual SV structure")
  },
  '09_callability'={
    q <- tab(file.path(run,"prepared/marker_catalog.tsv.gz"))
    statbar(c(nrow(q),sum(as.logical(q$pca_variable)),sum(as.logical(q$lfmm_complete_variable)),sum(as.logical(q$rda_complete_group_variable))),
            c("Input","PCA","LFMM2","RDA"),"ALT columns"); ttl("Allele eligibility")
  },
  '10_vif'={
    a<-tab(file.path(run,"prepared/environment_design.tsv"))
    plot(c(3,5,10),a$max_vif[a$unit=="group"],type="b",ylim=c(0,max(5,a$max_vif)*1.15),pch=16,col=palette[1],
         xlab="Number of SV PCs",ylab="Maximum VIF",xaxt="n")
    axis(1,c(3,5,10)); lines(c(3,5,10),a$max_vif[a$unit=="individual"],type="b",pch=17,col=palette[4])
    abline(h=5,lty=2,col=grey); legend("topleft",c("Group","Individual"),pch=c(16,17),col=palette[c(1,4)],bty="n")
    ttl("Design collinearity")
  },
  '11_rank'=scan(tab(file.path(run,paste0("partial_pc",pc),"associations.tsv.gz")),"p","Partial rank"),
  '12_lfmm'=scan(lf("associations.tsv.gz"),"p_gc","LFMM2"),
  '13_qq'={
    q<-lf("associations.tsv.gz")
    p<-sort(q$p_gc[q$environment==env & is.finite(q$p_gc)])
    x<--log10(ppoints(length(p))); y<--log10(pmax(p,1e-300))
    plot(x,y,pch=16,cex=.6,col=palette[1],xlab="Expected -log10 P",ylab="Observed -log10 P")
    abline(0,1,col=grey,lty=2); ttl(paste("LFMM2 Q–Q:",env))
  },
  '14_k'={
    v <- extread("lfmm_paired",paste0(env,".tsv.gz"))
    if (is.null(v)) { blank("K sensitivity","Requires the extended LFMM2 branch"); return() }
    n <- tapply(v$joint_q<threshold,v$joint_k,sum,na.rm=TRUE)
    statbar(as.vector(n),names(n),"Discoveries"); ttl(paste("Joint LFMM2 K:",env))
  },
  '15_paired'={
    a <- extread("lfmm_paired",paste0(env,".tsv.gz"))
    if (is.null(a)) { blank("Single vs joint LFMM2","Requires the extended LFMM2 branch"); return() }
    a<-a[a$joint_k==a$single_k,]
    plot(a$joint_beta,a$single_beta,pch=16,cex=.5,col=adjustcolor(palette[1],.6),xlab="Joint standardized beta",ylab="Single standardized beta")
    abline(h=0,v=0,col=light); abline(0,1,lty=2,col=grey); ttl(paste("Matched effects:",env))
  },
  '16_rda'={
    a<-ra("site_scores.tsv"); b<-ra("environment_arrows.tsv"); b<-b[b$term %in% cfg$environments,]
    plot(a$RDA1,a$RDA2,pch=16,cex=.65,col=palette[1],xlab="RDA1",ylab="RDA2")
    f <- .65*min(diff(range(a$RDA1))/max(diff(range(b$RDA1)),1e-6),diff(range(a$RDA2))/max(diff(range(b$RDA2)),1e-6))
    arrows(0,0,f*b$RDA1,f*b$RDA2,length=.08,col=palette[4]); text(f*b$RDA1,f*b$RDA2,b$term,pos=3,cex=.69,col=ink)
    ttl("Partial RDA ordination")
  },
  '17_rda_tests'={
    v<-vapply(c(3,5,10),function(k) tab(file.path(run,paste0("rda_pc",k),"global.tsv"))$global_p,0)
    statbar(v,c("PC3","PC5","PC10"),"Global permutation P");abline(h=threshold,lty=2,col=palette[4]); ttl("Overall RDA tests")
  },
  '18_rda_load'={
    a<-ra("axes.tsv"); statbar(a$q,a$axis,"Within-model BH q"); abline(h=threshold,lty=2,col=palette[4]);ttl("RDA axis gate")
  },
  '19_support'={
    a<-extread("association_sensitivity","evidence_counts.tsv")
    if(is.null(a)) { blank("Cross-method denominator","Requires association sensitivity output"); return() }
    z<-as.matrix(a[c("partial_tested","lfmm_tested","both_tested")])
    h<-barplot(t(z),beside=TRUE,names.arg=a$environment,col=palette[1:3],border=NA,ylab="Tested ALT columns")
    legend("bottomleft",c("Partial rank","LFMM2","Both"),fill=palette[1:3],cex=.64,bg="white",box.col=light)
    ttl("Association testable denominators")
  },
  '20_ml'={
    a<-tab(file.path(run,"ml/metrics.tsv"));a<-a[a$environment==env,]
    statbar(a$mae,c("Mean","Geography","SV","Geo + SV")[match(a$model,c("mean","geography","sv","geography_sv"))],"Held-out MAE")
    ttl(paste("Kernel ridge:",env))
  },
  '21_pred'={
    a<-tab(file.path(run,"ml/predictions.tsv"));a<-a[a$environment==env & a$model=="geography_sv",]
    plot(a$truth,a$prediction,pch=16,col=palette[1],cex=.65,xlab="Observed",ylab="Held-out prediction",asp=1)
    abline(0,1,lty=2,col=grey);ttl(paste("Out-of-block prediction:",env))
  },
  '22_blocks'=draw_geo(blocks=TRUE),
  '23_forest'={
    a<-extread("random_forest","metrics.tsv")
    if(is.null(a)) { blank("Random forest benchmark","Enable --forest in the extension runner"); return() }
    a<-a[a$environment==env,]; statbar(a$mae,c("Geography","Geo + SV","SV")[match(a$model,c("geography","geography_sv","sv"))],"Held-out MAE")
    ttl(paste("Random forest:",env))
  }, stop("Unknown panel: ",id))
}
formats <- c("png","svg","pdf")
output <- function(id, width, height, draw_fn) {
  for (extn in formats) {
    path <- file.path(out,paste0(id,".",extn))
    switch(extn,png=png(path,width=width,height=height,units="in",res=145,type="cairo"),
           svg=svg(path,width=width,height=height),pdf=cairo_pdf(path,width=width,height=height))
    tryCatch(draw_fn(),finally=dev.off())
  }
}
{
  for (id in registry$id) {
    size <- if(id=="05_breed_roster") c(12,8) else if(id %in% c("03_world","04_china","22_blocks")) c(9.4,5.7) else c(6.8,4.1)
    output(id,size[1],size[2],function() draw(id))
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

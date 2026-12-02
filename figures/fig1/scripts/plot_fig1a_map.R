library(grid)
world_extent <- c(-180,180,-50,81)
asia_extent <- c(72,139,5,55)
read_relief <- function(scripts, assets, extent) {
  python <- Sys.getenv("FIG1_PYTHON", "python3")
  temp <- tempfile()
  on.exit(unlink(temp))
  paths <- c(file.path(scripts,"read_relief.py"),file.path(assets,"NE1_50M_SR_W.jpg"))
  status <- system2(python,c(shQuote(paths),shQuote(temp),extent))
  if(status!=0L) stop("Relief extraction failed. The selected Python needs Pillow.")
  con <- file(temp,"rb")
  on.exit(close(con),add=TRUE,after=FALSE)
  header <- raw()
  repeat {
    ch <- readBin(con,"raw",1L)
    if(ch==as.raw(10L)) break
    header <- c(header,ch)
  }
  dim <- scan(text=rawToChar(header),quiet=TRUE)
  rgb <- matrix(as.integer(readBin(con,"raw",3*prod(dim))),nrow=3)
  as.raster(matrix(grDevices::rgb(rgb[1,],rgb[2,],rgb[3,],maxColorValue=255),
                   nrow=dim[2],byrow=TRUE))
}
read_geometry <- function(path) {
  features <- jsonlite::fromJSON(path,simplifyVector=FALSE)$features
  result <- list()
  for(feature in features) {
    g <- feature$geometry
    if(is.null(g) || identical(feature$properties$adcode,"100000_JD")) next
    pieces <- switch(g$type,Polygon=g$coordinates[1],
                     MultiPolygon=lapply(g$coordinates,function(p) p[[1]]),
                     LineString=list(g$coordinates),MultiLineString=g$coordinates,list())
    result <- c(result,lapply(pieces,function(r) do.call(rbind,lapply(r,unlist))))
  }
  result
}
draw_edges <- function(lines,col,width) {
  for(line in lines) grid.lines(unit(line[,1],"native"),unit(line[,2],"native"),
                                gp=gpar(col=col,lwd=width))
}
point_radius <- function(n) .31*sqrt(n)
draw_mark <- function(cx,cy,counts) {
  rad <- point_radius(sum(counts))
  if(length(counts)==1L) {
    grid.circle(cx,cy,r=unit(rad,"mm"),gp=gpar(fill=palette[names(counts)],col="white",lwd=.6))
  } else {
    angles <- 2*pi*c(0,cumsum(counts))/sum(counts)
    for(i in seq_along(counts)) {
      theta <- seq(angles[i],angles[i+1],length.out=35)
      grid.polygon(unit.c(cx,cx+unit(rad*cos(theta),"mm")),
                   unit.c(cy,cy+unit(rad*sin(theta),"mm")),
                   gp=gpar(fill=palette[names(counts)[i]],col="white",lwd=.45))
    }
    grid.circle(cx,cy,r=unit(rad,"mm"),gp=gpar(fill=NA,col="white",lwd=.6))
  }
}
plot_territory <- function(x,y,w,h,extent,relief,geometry,map,detail=FALSE) {
  vp <- viewport(x=unit(x,"mm"),y=unit(y,"mm"),width=unit(w,"mm"),height=unit(h,"mm"),
                 just=c("left","bottom"),xscale=extent[1:2],yscale=extent[3:4],clip="on")
  pushViewport(vp)
  grid.raster(relief,width=unit(1,"npc"),height=unit(1,"npc"),interpolate=TRUE)
  draw_edges(geometry$world,"#6D838A",.4)
  if(detail) {
    draw_edges(geometry$provinces,"#536B72",.57)
    draw_edges(geometry$maritime,"#536B72",.7)
  } else {
    grid.rect(unit(mean(asia_extent[1:2]),"native"),unit(mean(asia_extent[3:4]),"native"),
      width=unit(diff(asia_extent[1:2]),"native"),height=unit(diff(asia_extent[3:4]),"native"),
      gp=gpar(fill=NA,col="#274456",lwd=1.5,lty=2))
  }
  selected <- subset(map,lon>=extent[1]&lon<=extent[2]&lat>=extent[3]&lat<=extent[4])
  locations <- split(selected,interaction(selected$lon,selected$lat,drop=TRUE))
  locations <- locations[order(vapply(locations,function(d) sum(d$sample_count),0),decreasing=TRUE)]
  for(d in locations) draw_mark(unit(d$lon[1],"native"),unit(d$lat[1],"native"),
                                setNames(d$sample_count,d$population_category))
  grid.rect(gp=gpar(fill=NA,col="#859AA6",lwd=.7))
  popViewport()
}
label_outside <- function(labels,x,y,w,h,style) {
  d <- subset(labels,lon>=asia_extent[1]&lon<=asia_extent[2]&lat>=asia_extent[3]&lat<=asia_extent[4])
  d <- d[order(-d$sample_count,d$English_name),]
  d <- d[!duplicated(d[c("lon","lat")]),]
  for(left in c(TRUE,FALSE)) {
    a <- head(d[(d$lon<mean(asia_extent[1:2]))==left,],10)
    if(!nrow(a)) next
    a <- a[order(a$lat,decreasing=TRUE),]
    tx <- if(left) x-3 else x+w+3
    ty <- seq(y+h-3,y+3,length.out=nrow(a))
    px <- x+w*(a$lon-asia_extent[1])/diff(asia_extent[1:2])
    py <- y+h*(a$lat-asia_extent[3])/diff(asia_extent[3:4])
    for(i in seq_len(nrow(a))) {
      grid.lines(unit(c(px[i],if(left) x else x+w,tx),"mm"),
                 unit(c(py[i],ty[i],ty[i]),"mm"),gp=gpar(col="#577681",lwd=.48))
      grid.text(a$English_name[i],unit(tx+if(left) -1 else 1,"mm"),unit(ty[i],"mm"),
                just=if(left) "right" else "left",gp=gpar(col=ink,fontsize=if(style=="ppt") 7.6 else 6.6))
    }
  }
}
plot_distribution <- function(d,relief,geometry,style,subtitle) {
  grid.newpage()
  caption <- function(label,x,y,size=8.5,color=ink,bold=FALSE) grid.text(label,unit(x,"mm"),unit(y,"mm"),
    just="left",gp=gpar(col=color,fontsize=size,fontface=if(bold) "bold" else "plain"))
  caption(if(style=="ppt") "Geographic distribution of the chicken SV–GEA cohort" else
    "Geographic distribution",10,258,if(style=="ppt") 18 else 13,bold=TRUE)
  caption(subtitle,10,251,8.5,muted)
  caption("World distribution",10,243,8.7,bold=TRUE)
  caption("East and South Asia",10,151,8.7,bold=TRUE)
  plot_territory(10,153,240,240*131/360,world_extent,relief$world,geometry,d$map)
  plot_territory(48,26,164,164*50/67,asia_extent,relief$asia,geometry,d$map,TRUE)
  label_outside(d$labels,48,26,164,164*50/67,style)
  for(i in seq_along(palette)) {
    x <- c(13,66,112,160)[i]
    draw_mark(unit(x,"mm"),unit(16,"mm"),setNames(22,names(palette)[i]))
    caption(names(palette)[i],x+3.6,16,7.6)
  }
  for(i in seq_along(c(5,20,45))) {
    n <- c(5,20,45)[i]
    x <- c(214,229,246)[i]
    grid.circle(unit(x,"mm"),unit(16,"mm"),r=unit(point_radius(n),"mm"),gp=gpar(fill="white",col=ink,lwd=.6))
    caption(n,x+2.8,16,6.7)
  }
  caption("Coordinates represent breed or regional proxies and documented sampling locations. Marker area represents individuals.",10,7,7.5,muted)
}

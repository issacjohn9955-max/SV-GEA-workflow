#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here,"../.."))
out <- if(length(args)) args[1] else file.path(here,"output")
cohorts <- if(length(args)>1) args[2] else c("gea","qc")
stopifnot(all(cohorts %in% c("gea","qc")),capabilities("cairo"))
source(file.path(here,"prepare_fig1_data.R"))
source(file.path(here,"theme.R"))
source(file.path(here,"plot_fig1a_map.R"))
source(file.path(here,"plot_fig1b_selected.R"))
source(file.path(here,"plot_fig1c_population.R"))
geo <- list(world=read_geometry(file.path(root,"figures/assets/world_countries_110m.geojson")),
  provinces=read_geometry(file.path(here,"assets/china_provinces.geojson")),
  maritime=read_geometry(file.path(here,"assets/china_maritime.geojson")))
relief <- list(world=read_relief(here,world_extent),asia=read_relief(here,asia_extent))

save_plot <- function(folder,stem,width,height,source_file,draw) {
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  if(!file.copy(file.path(here,source_file),file.path(folder,"plot.R"),overwrite=TRUE)) stop("Cannot copy the paired R source.")
  for(ext in c("png","pdf","svg")) {
    path <- file.path(folder,paste0(stem,".",ext))
    switch(ext,png=png(path,width=width,height=height,res=600,units="mm",type="cairo",bg="white"),
           pdf=cairo_pdf(path,width=width/25.4,height=height/25.4,bg="white"),
           svg=svg(path,width=width/25.4,height=height/25.4,bg="white"))
    tryCatch(draw(),finally=dev.off())
  }
}
for(cohort in cohorts) {
  folder <- file.path(out,cohort)
  d <- prepare_fig1(root,here,folder,cohort)
  subtitle <- cohort_note(d$data,cohort)
  for(style in c("paper","ppt")) {
    dest <- file.path(folder,style)
    save_plot(file.path(dest,"Fig1A"),"Fig1A_map",260,266,"plot_fig1a_map.R",
      function() plot_distribution(d,relief,geo,style,subtitle))
    for(lollipop in c(FALSE,TRUE)) {
      stem <- if(lollipop) "Fig1B_lollipop" else "Fig1B_bar"
      save_plot(file.path(dest,stem),stem,200,92,"plot_fig1b_selected.R",
        function() plot_selected(d$selected,style,lollipop,subtitle))
    }
    save_plot(file.path(dest,"Fig1C_bar"),"Fig1C_bar",215,137,"plot_fig1c_population.R",
      function() plot_population_bar(d$counts,style,subtitle))
    save_plot(file.path(dest,"Fig1C_sunburst"),"Fig1C_sunburst",232,143,"plot_fig1c_population.R",
      function() plot_population_ring(d$breeds,style,subtitle,file.path(dest,"Fig1C_sunburst")))
  }
  message(subtitle)
  print(d$counts)
}

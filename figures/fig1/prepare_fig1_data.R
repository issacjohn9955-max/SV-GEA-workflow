read_tsv <- function(path) read.delim(path, check.names=FALSE, na.strings=c("", "NA"))
write_tsv <- function(data,path) write.table(data,path,sep="\t",row.names=FALSE,quote=FALSE,na="")
prepare_fig1 <- function(root, here, output, cohort) {
  pointer <- jsonlite::fromJSON(file.path(root,"CURRENT_PANEL.json"))
  checksum <- function(path) strsplit(system2("sha256sum",shQuote(path),stdout=TRUE)," ",fixed=TRUE)[[1]][1]
  manifest_path <- file.path(root,pointer$manifest)
  stopifnot(checksum(manifest_path)==pointer$manifest_sha256)
  manifest <- jsonlite::fromJSON(manifest_path)
  for(name in c("samples.tsv","groups.tsv","environment.tsv","environment_provenance.tsv")) {
    if(!identical(checksum(file.path(dirname(manifest_path),name)),manifest$files[[name]]$sha256))
      stop("Frozen input checksum mismatch: ",name)
  }
  frozen <- file.path(root,"final_panel")
  samples <- read_tsv(file.path(frozen,"samples.tsv"))
  groups <- read_tsv(file.path(frozen,"groups.tsv"))
  env <- read_tsv(file.path(frozen,"environment.tsv"))
  provenance <- read_tsv(file.path(frozen,"environment_provenance.tsv"))
  registry <- read_tsv(file.path(root,"final_panel_pilot/environment_audit/retained_sample_alignment.tsv"))
  stopifnot(pointer$panel_id==manifest$panel_id,
            nrow(samples)==manifest$samples, nrow(groups)==manifest$groups,
            !anyDuplicated(groups$group), !anyDuplicated(samples$sample),
            !anyDuplicated(provenance$sample), !anyDuplicated(env$sample),
            !anyDuplicated(registry$sample), setequal(samples$sample,provenance$sample),
            setequal(samples$sample,env$sample),
            setequal(samples$sample,registry$sample[registry$pilot_status=="pilot_included"]))
  idx <- match(samples$group,groups$group)
  ev <- env[match(samples$sample,env$sample),]
  stopifnot(!anyNA(idx), identical(as.character(samples$group),as.character(ev$group)),
            all(table(factor(samples$group,levels=groups$group))==groups$n_samples),
            all(abs(ev$lon-groups$lon[idx])<1e-7), all(abs(ev$lat-groups$lat[idx])<1e-7))
  x <- data.frame(sample=samples$sample,group=samples$group,
                  raw_breed=provenance$breed[match(samples$sample,provenance$sample)],
                  lon=ev$lon,lat=ev$lat,
                  coordinate_evidence=provenance$precision[match(samples$sample,provenance$sample)])
  if(cohort=="qc") {
    stopifnot(all(registry$GT_header_verified %in% c(TRUE,"True","TRUE")))
    x <- data.frame(sample=registry$sample,group=registry$group,raw_breed=registry$display_breed,
                    lon=registry$lon,lat=registry$lat,coordinate_evidence=registry$geography_precision)
  }
  classification <- read_tsv(file.path(here,"data/breed_classification.tsv"))
  look <- match(x$raw_breed,classification$raw_breed)
  if (anyNA(look)) stop("Add reviewed breed labels to the classification TSV: ",
                        paste(unique(x$raw_breed[is.na(look)]),collapse=", "))
  stopifnot(!anyDuplicated(classification$raw_breed))
  data <- cbind(x,classification[look,setdiff(names(classification),"raw_breed")])
  data$point_status <- ifelse(is.finite(data$lon)&is.finite(data$lat),"Mapped","Location unresolved")
  stopifnot(all(abs(data$lon)<=180,na.rm=TRUE),all(abs(data$lat)<=90,na.rm=TRUE))
  data$sample_count <- 1L
  by_breed <- aggregate(sample_count~normalized_breed+English_name+population_category+geographic_region,data,sum)
  selected <- subset(by_breed,population_category=="Selected breeds")
  counts <- aggregate(sample_count~population_category+geographic_region,data,sum)
  mapped <- subset(data,point_status=="Mapped")
  map <- aggregate(sample_count~lon+lat+population_category,mapped,sum)
  labels <- aggregate(sample_count~lon+lat+English_name,mapped,sum)
  category <- aggregate(sample_count~population_category,data,sum)
  stopifnot(sum(by_breed$sample_count)==nrow(data),sum(counts$sample_count)==nrow(data),
            sum(map$sample_count)==nrow(mapped))
  dir.create(file.path(output,"data"),recursive=TRUE,showWarnings=FALSE)
  dir.create(file.path(output,"validation"),recursive=TRUE,showWarnings=FALSE)
  classification$sample_count <- tabulate(look,nbins=nrow(classification))
  tables <- list(individual_classification=data,classification_audit=classification,
                 selected_breed_counts=selected,regional_counts=counts,breed_counts=by_breed,
                 mapped_groups=map,map_label_counts=labels,category_counts=category)
  for(name in names(tables)) write_tsv(tables[[name]],file.path(output,"data",paste0(name,".tsv")))
  jsonlite::write_json(list(panel=manifest$panel_id,cohort=cohort,individuals=nrow(data),
    original_labels=length(unique(data$raw_breed)),normalized_labels=length(unique(data$normalized_breed)),
    frozen_records=manifest$records,geographic_points=nrow(unique(map[c("lon","lat")])),
    mapped=nrow(mapped),unmapped=nrow(data)-nrow(mapped),
    mixed_points=sum(table(interaction(map$lon,map$lat,drop=TRUE))>1L)),
    file.path(output,"validation/validation.json"),auto_unbox=TRUE,pretty=TRUE)
  list(data=data,selected=selected,counts=counts,breeds=by_breed,map=map,labels=labels)
}

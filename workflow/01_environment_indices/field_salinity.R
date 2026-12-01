# Match measured salinity to plot and horizon using the original field workbook.
field_salinity_means <- function(field) {
  p <- as.data.frame(readxl::read_excel(file.path(field, "datos/Bacterias_Fisicos_y_nutrientes.xlsx"), sheet="Fisicoquimicos"))
  mapping <- read_tab(file.path(field, "config/sitios_estadios.csv"))
  d <- data.frame(locality=trimws(as.character(p[[1]])), local_site=trimws(as.character(p[[9]])),
    depth=trimws(as.character(p[[11]])), salinity=as.numeric(p[[13]]))
  d <- d[d$depth != "Sup", ]
  d$depth_cm <- as.integer(d$depth)
  assert(!anyDuplicated(mapping[c("locality", "local_site")]), "Duplicate field site mapping")
  d <- merge(d, mapping[c("locality", "local_site", "site_id")], by=c("locality", "local_site"))
  assert(nrow(d)==171L && all(table(interaction(d$site_id,d$depth_cm,drop=TRUE))==3L),
    "Expected three salinity measurements per plot and horizon")
  z <- aggregate(d$salinity,d[c("site_id","depth_cm")],mean)
  names(z)[3] <- "salinity_ups"
  z
}
match_field_salinity <- function(metadata, field_means, validate=TRUE) {
  key <- paste(sub("_[^_]+$", "", metadata$sample_id),metadata$depth_cm)
  reference <- field_means$salinity_ups[match(key,paste(field_means$site_id,field_means$depth_cm))]
  assert(!anyNA(reference), "Missing plot-horizon salinity in the field workbook")
  if(validate) assert(all(is.finite(metadata$salinity_ups)) &&
      all(abs(metadata$salinity_ups-reference)<=1e-8),
      "Salinity differs between metadata and the field workbook; reconcile the input files before analysis")
  metadata$salinity_ups <- reference
  metadata
}

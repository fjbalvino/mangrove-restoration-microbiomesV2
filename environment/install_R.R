# Install only missing packages. Existing installations are not upgraded silently.
required <- c("readxl", "data.table", "lme4", "lmerTest", "pbkrtest", "emmeans",
              "ggplot2", "patchwork", "jsonlite", "digest", "clubSandwich",
              "vegan", "permute", "dplyr", "numDeriv", "png", "jpeg", "maps")
if ("--titan" %in% commandArgs(TRUE)) required <- c(required,"diptest","TITAN2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) install.packages(missing, repos="https://cloud.r-project.org")
stopifnot(all(vapply(required, requireNamespace, logical(1), quietly=TRUE)))
versions <- setNames(vapply(required, function(p) as.character(packageVersion(p)), ""), required)
print(versions)
if ("TITAN2" %in% required && versions[["TITAN2"]] != "2.4.4")
  stop("TITAN2 2.4.4 is required; installed version is ",versions[["TITAN2"]],". See environment/README.md")
sessionInfo()


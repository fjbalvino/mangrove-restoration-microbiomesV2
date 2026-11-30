# Install only missing packages. Existing installations are not upgraded silently.
required <- c("readxl", "data.table", "lme4", "lmerTest", "pbkrtest", "emmeans",
              "ggplot2", "patchwork", "jsonlite", "digest", "clubSandwich",
              "vegan", "permute", "dplyr", "numDeriv")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
stopifnot(all(vapply(required, requireNamespace, logical(1), quietly = TRUE)))
print(setNames(vapply(required, function(p) as.character(packageVersion(p)), ""), required))
sessionInfo()

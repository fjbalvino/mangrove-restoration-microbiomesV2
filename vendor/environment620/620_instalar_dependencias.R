options(repos=c(CRAN="https://cloud.r-project.org"))
p <- c("readxl","data.table","lme4","pbkrtest","emmeans","ggplot2","patchwork","jsonlite","digest","clubSandwich")
missing <- p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)]
if (length(missing)) install.packages(missing)
still_missing <- p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)]
if (length(still_missing)) stop("No se instalaron: ",paste(still_missing,collapse=", "))
cat("Dependencias disponibles. R ",as.character(getRversion()),"\n",sep="")

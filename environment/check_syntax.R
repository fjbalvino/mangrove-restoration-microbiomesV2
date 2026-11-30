# Parse every R source without loading optional packages or study data.
files <- c('run_analysis.R',list.files(c('workflow','environment','tests'),pattern="\\.R$",recursive=TRUE,full.names=TRUE))
for (file in files) parse(file)
cat("Parsed",length(files),"R source files.\n")

# Parse every R source without loading optional packages or study data.
files <- list.files("workflow",pattern="\\.R$",recursive=TRUE,full.names=TRUE)
for (file in files) parse(file)
cat("Parsed",length(files),"R source files.\n")

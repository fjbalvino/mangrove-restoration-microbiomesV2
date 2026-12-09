args <- commandArgs(TRUE)
stopifnot(length(args)==3)
release <- args[1]; upstream <- args[2]; output <- args[3]
io <- file.path(upstream,'study_io.R')
indices <- file.path(upstream,'build_indices.R')
if (!file.exists(io)) io <- file.path(upstream,'workflow','lib','study_io.R')
if (!file.exists(indices)) indices <- file.path(upstream,'workflow','01_environment_indices','build_indices.R')
source(io)
source(indices)
# Only row binding is replaced with base R; numerical source functions are unchanged.
bind_rows <- function(x) do.call(rbind,x)
m <- read.csv(file.path(output,'metadata_restauracion_manglares.csv'),check.names=FALSE)
cal <- read.csv(file.path(release,'indices','MHI_calibration.csv'))
hm <- read.csv(file.path(release,'indices','HI_design.csv'))
cl <- read.csv(file.path(release,'indices','HI_CLR.csv'),row.names=1,check.names=FALSE)
results <- list()
compare <- function(name, reference, value, sign_equivalent=FALSE) {
 s <- if(sign_equivalent && sum(reference*value)<0) -1 else 1
 error <- max(abs(reference*s-value))
 results[[length(results)+1]] <<- data.frame(variable=name,max_absolute_error=error,reference_sign=s,passed=error<1e-8)
}
for (b in names(BLOCKS)) {
 p <- calculate_pca(m,BLOCKS[[b]],ANCHORS[[b]])
 for (k in 1:2) compare(paste0(b,'_PC',k),p$scores[,k],m[[paste0(b,'_PC',k)]],k==2)
}
p <- calculate_pca(m,setdiff(VARIABLES,'shdi'))
for(k in 1:3) compare(paste0('ECI_PC',k),p$scores[,k],m[[paste0('ECI_PC',k)]],TRUE)
h <- environmental_mhi(cal)$scores
compare('MHI_local',h$MHI_local[match(m$sample_id,h$sample_id)],m$MHI_local)
h <- taxonomic_hi(as.matrix(cl),hm)$scores
compare('HI',h$HI[match(m$sample_id,h$sample_id)],m$HI)
compare('RBMA1',h$HI[match(m$sample_id,h$sample_id)],m$RBMA1)
r <- do.call(rbind,results)
write.table(r,file.path(output,'21_independent_R_validation.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
print(r)
stopifnot(all(r$passed))

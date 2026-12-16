#!/usr/bin/env Rscript
# Run from extracted Data 1: Rscript 41c/41c_reference_core.R . 41c_reference_core_$(date +%Y%m%d_%H%M%S)
# Descriptive analyses. No additional significance tests or unsequenced microbial profiles.
args <- commandArgs(TRUE)
stopifnot(length(args)==2,dir.exists(args[1]),!file.exists(args[2]))
out <- args[2]
dir.create(out,recursive=TRUE)
read <- function(p) read.table(file.path(args[1],p),header=TRUE,sep=if(endsWith(p,"tsv")) "\t" else ",",
                               comment.char="",quote="\"",stringsAsFactors=FALSE)
emit <- function(x,n) write.table(x,file.path(out,paste0(n,".tsv")),sep="\t",row.names=FALSE,quote=FALSE)
d <- read("source_data/environment_57_plot_depth_means.tsv")
m <- d$matched_51==1
stopifnot(nrow(d)==57,sum(m)==51,all(table(d$site_id,d$depth_cm)==1),!anyDuplicated(d$sample_id[m]),
          all(d$stage[!m]=="Conserved"),setequal(d$site_id[!m],c("CC7","TX2")))
# Keep scaling fitted on the 51 paired observations. Compare centroids in the same coordinates.
z <- as.matrix(d[c("salinity","pH","redox","sulfide","ammoniacal_N")])
for(j in 4:5) z[,j] <- asinh(z[,j]/median(z[m & z[,j]>0,j]))
# Match the original recorded redox precision for the sequenced cohort.
design <- read("source_data/sample_design.tsv")
j <- match(d$sample_id[m],design$sample_id)
stopifnot(!anyNA(j),!anyDuplicated(j),all(abs(z[m,"redox"]-design$redox_shallow_mv[j])<0.1))
z[m,"redox"] <- design$redox_shallow_mv[j]
z <- scale(z,center=colMeans(z[m,]),scale=apply(z[m,],2,sd))
original <- read("41/data/02_ambiente_z.csv")
refz <- as.matrix(original[match(d$sample_id[m],original$muestra),c("salinidad","pH","Eh","sulfuro","N_amoniacal")])
stopifnot(max(abs(z[m,]-refz))<1e-8)
z[m,] <- refz
base <- read("tables/Table_S6.tsv")
rows <- list()
for(i in seq_len(nrow(base))) {
 ix <- which(d$locality==base$Site[i] & d$depth_cm==base$cm[i])
 a <- ix[startsWith(d$stage[ix],"Advanced")]
 b <- ix[d$stage[ix]=="Degraded"]
 cc <- ix[d$stage[ix]=="Conserved"]
 cc <- cc[order(!m[cc])]
 stopifnot(length(a)==1,length(b)==1,sum(m[cc])==1)
 choices <- list(sequenced=cc[1])
 if(length(cc)==2) choices <- c(choices,list(additional=cc[2],centroid=cc))
 for(type in names(choices)){
  cids <- choices[[type]]
  s <- mean(d$salinity[cids])
  ref <- colMeans(z[cids,,drop=FALSE])
  distC <- function(k) sqrt(sum((z[k,]-ref)^2))
  sa <- abs(d$salinity[a]-s); sb <- abs(d$salinity[b]-s)
  ca <- distC(a); cb <- distC(b)
  stopifnot(sb>0,cb>0)
  rows[[length(rows)+1]] <- data.frame(Site=base$Site[i],cm=base$cm[i],type,
   reference=paste(d$site_id[cids],collapse="+"),A=d$site_id[a],D=d$site_id[b],
   salinity_C=s,salinity_A=d$salinity[a],salinity_D=d$salinity[b],
   abs_DC=sb,abs_AC=sa,Salinity=100*(1-sa/sb),chem_DC=cb,chem_AC=ca,Chemistry=100*(1-ca/cb))
 }
}
ans <- do.call(rbind,rows)
main <- subset(ans,type=="sequenced")
stopifnot(nrow(main)==9,nrow(ans)==21,max(abs(main$Salinity-base$Salinity))<0.00501,
          max(abs(main$Chemistry-base$Chemistry))<0.00501)
emit(ans,"Table_S6B")
# Cross-reference fixed lists, without assigning outside-panel KOs to a functional class.
core <- read("source_data/core_membership_KO.tsv")
panel <- read("38/01_cobertura_KO.csv")
loc <- read("39/resultados/09_KO_exploracion.csv")
depth <- subset(read("source_data/profundidad_437_sensibilidades.tsv"),variant=="primary")
stopifnot(!anyDuplicated(core$feature),!anyDuplicated(panel$KO),!anyDuplicated(loc$id),
          !anyDuplicated(depth$KO),nrow(panel)==748,nrow(depth)==437,
          setequal(depth$KO,panel$KO[as.logical(panel$elegible)]))
id <- core$feature[core$reference_core]
stopifnot(length(id)==1647,all(id %in% loc$id))
u <- union(id,panel$KO)
x <- data.frame(KO=u,core=u %in% id,cycles=panel$ciclos[match(u,panel$KO)],
 eligible=u %in% depth$KO,locality_q=loc$q_BH[match(u,loc$id)],
 depth_Holm=depth$p_Holm_437[match(u,depth$KO)],ratio=depth$razon_mediana[match(u,depth$KO)])
summ <- function(label,h) {
 y <- x[h,,drop=FALSE]
 data.frame(group=label,n=nrow(y),locality_tested=sum(!is.na(y$locality_q)),locality_hits=sum(y$locality_q<=0.05,na.rm=TRUE),
 depth_tested=sum(y$eligible),depth_hits=sum(y$depth_Holm<0.05,na.rm=TRUE),
 both=sum(y$depth_Holm<0.05 & y$locality_q<=0.05,na.rm=TRUE))
}
tab <- rbind(summ("Core",x$core),summ("Core in catalogue",x$core & !is.na(x$cycles)),
 summ("Eligible",x$eligible),summ("Eligible core",x$eligible & x$core),summ("Eligible outside core",x$eligible & !x$core))
for(k in c("C","N","S","P","CH4_C1")) tab <- rbind(tab,summ(k,x$core & grepl(paste0("(^|;)",k,"(;|$)"),x$cycles)))
stopifnot(tab$locality_hits[1]==662,tab$locality_hits[3]==193,tab$depth_hits[3]==56)
emit(tab,"Table_S3E")
emit(x,"core_panel_membership")
stopifnot(all(x$ratio[x$core & !is.na(x$depth_Holm) & x$depth_Holm<0.05]<1))
print(tab)
print(subset(x,KO %in% c("K00284","K11180","K00937")))

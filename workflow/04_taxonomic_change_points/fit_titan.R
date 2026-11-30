#!/usr/bin/env Rscript
# Optional original analysis: global and depth-specific TITAN2 from counts.
args <- commandArgs(TRUE)
arg <- function(k,default=NULL) {i<-match(k,args);if(is.na(i)){if(is.null(default))stop('Missing ',k);return(default)};args[i+1L]}
if(!requireNamespace('TITAN2',quietly=TRUE)) stop('Install TITAN2 2.4.4 first; see environment/README.md')
if(as.character(packageVersion('TITAN2'))!='2.4.4')stop('This study uses TITAN2 2.4.4')
out<-arg('--out');dir.create(out,recursive=TRUE,showWarnings=FALSE)
nperm<-as.integer(arg('--n-perm','999'));nboot<-as.integer(arg('--n-boot','500'))
stopifnot(nperm>=19L,nboot>=5L)
strata<-strsplit(arg('--strata','Global,5,20,40'),',',fixed=TRUE)[[1]]
stopifnot(all(strata %in% c('Global','5','20','40')))
requested_axes<-strsplit(arg('--axes','all'),',',fixed=TRUE)[[1]]
meta<-read.csv(arg('--metadata'),check.names=FALSE);rownames(meta)<-meta$sample_id
meta$profile_id<-sub('_[123]$','',meta$sample_id)
counts<-as.matrix(read.delim(arg('--counts'),row.names=1,check.names=FALSE))
ids<-as.character(read.delim(arg('--candidates'),check.names=FALSE,colClasses='character')$taxon_id)
stopifnot(length(ids)>1,!anyDuplicated(ids),all(ids %in% rownames(counts)),all(table(meta$profile_id)==3L))
x<-t(counts[ids,meta$sample_id,drop=FALSE]);stopifnot(all(rowSums(x)>0))
hellinger<-sqrt(x/rowSums(x))
global_order<-c('MHI_local','nutrients_redox_PC1','physicochemical_PC1','moisture_stress_PC1','water_inundation_PC1','vegetation_landscape_PC1')
depth_order<-c('MHI_local','moisture_stress_PC1','nutrients_redox_PC1','physicochemical_PC1','vegetation_landscape_PC1','water_inundation_PC1')
if(identical(requested_axes,'all'))requested_axes<-global_order
stopifnot(all(requested_axes %in% global_order),all(vapply(meta[,global_order],function(x)all(is.finite(x)),logical(1))))
writeLines(c(paste('numPerm',nperm),paste('nBoot',nboot),'minSplt 5','purity 0.95','reliability 0.95',
 paste('strata',paste(strata,collapse=',')),paste('axes',paste(requested_axes,collapse=','))),file.path(out,'parameters.txt'))
manifest<-list();thresholds<-list();indicators<-list()
fit_one<-function(stratum,axis,env,txa){
 cat('TITAN2',stratum,axis,nrow(txa),ncol(txa),'\n');flush.console()
 fit<-TITAN2::titan(env,txa,minSplt=5,numPerm=nperm,boot=TRUE,nBoot=nboot,imax=FALSE,ivTot=FALSE,pur.cut=.95,rel.cut=.95,ncpus=1,memory=FALSE)
 name<-paste0(stratum,'__',axis,'.rds');saveRDS(fit,file.path(out,name))
 manifest[[length(manifest)+1L]]<<-data.frame(stratum,gradient=axis,rds=name)
 spp<-as.data.frame(fit$sppmax,check.names=FALSE)
 retained<-spp$purity>=.95 & spp$reliability>=.95
 indicators[[length(indicators)+1L]]<<-data.frame(stratum,gradient=axis,taxon_id=rownames(spp),direction=ifelse(spp$maxgrp==1,'z-','z+'),cp=spp$zenv.cp,purity=spp$purity,reliability=spp$reliability,retained)
 for(d in 1:2){
  n<-sum(retained & spp$maxgrp==d);key<-paste0('fsumz',c('-','+')[d])
  vals<-as.numeric(fit$sumz.cp[key,c('cp','0.05','0.10','0.50','0.90','0.95')])
  if(n==0) vals[]<-NA_real_
  thresholds[[length(thresholds)+1L]]<<-data.frame(stratum,gradient=axis,direction=c('z-','z+')[d],n_profiles=nrow(txa),n_taxa=ncol(txa),n_indicators=n,cp=vals[1],q05=vals[2],q10=vals[3],q50=vals[4],q90=vals[5],q95=vals[6])
 }
 write.csv(do.call(rbind,manifest),file.path(out,'fits.csv'),row.names=FALSE)
}
global_taxa<-rowsum(hellinger,meta$profile_id,reorder=FALSE)/3
global_env<-sapply(global_order,function(a) rowsum(meta[[a]],meta$profile_id,reorder=FALSE)[,1]/3)
set.seed(123)
for(axis in global_order)if('Global' %in% strata && axis %in% requested_axes)fit_one('Global',axis,global_env[,axis],global_taxa)
for(j in seq_along(c(5,20,40))){
 depth<-c(5,20,40)[j];if(!as.character(depth) %in% strata)next;take<-meta$depth_cm==depth
 keep<-colSums(x[take,,drop=FALSE]>0)>=3 & colSums(x[take,,drop=FALSE])>=1 & apply(hellinger[take,,drop=FALSE],2,var)>0
 for(k in seq_along(depth_order)){
  set.seed(123+(j-1)*6+k);axis<-depth_order[k];if(!axis %in% requested_axes)next
  fit_one(as.character(depth),axis,meta[[axis]][take],hellinger[take,keep,drop=FALSE])
 }
}
tab<-do.call(rbind,thresholds);write.csv(tab,file.path(out,'TITAN_thresholds.csv'),row.names=FALSE)
write.csv(do.call(rbind,indicators),file.path(out,'TITAN_taxon_associations.csv'),row.names=FALSE)
draw<-function(){
 par(mfrow=c(2,3),mar=c(4,5,2,1))
 for(axis in depth_order[depth_order %in% requested_axes]){
  z<-tab[tab$gradient==axis,];yy<-match(z$stratum,c('Global','5','20','40'))+ifelse(z$direction=='z-',-.12,.12)
  ok<-is.finite(z$cp);limits<-if(any(ok))range(c(z$q05[ok],z$q95[ok])) else c(-1,1)
  plot(NA,xlim=limits,ylim=c(4.5,.5),yaxt='n',xlab='Environmental axis',ylab='',main=axis)
  graphics::axis(2,at=1:4,labels=c('Global','5 cm','20 cm','40 cm'),las=1)
  colors<-ifelse(z$direction=='z-','#0072b2','#d18c35')
  segments(z$q05[ok],yy[ok],z$q95[ok],yy[ok],col=colors[ok],lwd=1)
  segments(z$q10[ok],yy[ok],z$q90[ok],yy[ok],col=colors[ok],lwd=3)
  points(z$cp[ok],yy[ok],pch=16,col=colors[ok])
 }
}
png(file.path(out,'Taxonomic_change_points.png'),width=4800,height=3000,res=600);draw();dev.off()
pdf(file.path(out,'Taxonomic_change_points.pdf'),width=8,height=5);draw();dev.off()
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

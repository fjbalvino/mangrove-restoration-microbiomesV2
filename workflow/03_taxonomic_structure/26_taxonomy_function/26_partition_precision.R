# Update an initial script-26 output to 99,999 permutations, without refitting unchanged analyses.
# Usage: Rscript 26_partition_precision.R OUTDIR
options(stringsAsFactors=FALSE,digits=16,warn=1)
suppressPackageStartupMessages({library(vegan);library(permute)})
out<-commandArgs(TRUE)[1];stopifnot(file.exists(file.path(out,'STATUS.txt')))
archive<-file.path(out,'initial_9999_partition');if(dir.exists(archive))stop('Precision already attempted')
dir.create(archive);writeLines('RUNNING_PRECISION',file.path(out,'STATUS.txt'))
m<-read.csv(file.path(out,'metadata_analysis.csv'));m$locality<-factor(m$locality,levels=c('Carmen','Cozumel','Tuxpan'));m$restoration4<-factor(m$restoration4,levels=c('Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved'))
vt<-read.csv(file.path(out,'partition_tests.csv'));file.copy(file.path(out,'partition_tests.csv'),archive)
make_perm<-function(blocks,seed,n=99999L){
 set.seed(seed);nn<-length(blocks);p<-matrix(integer(),ncol=nn);ctl<-how(nperm=n,blocks=blocks,within=Within(type='free'))
 while(nrow(p)<n){p<-as.matrix(unique(as.data.frame(rbind(p,shuffleSet(nn,nset=n-nrow(p),control=ctl)))));p<-p[apply(p,1,function(i)!all(i==seq_len(nn))),,drop=FALSE]}
 p<-p[seq_len(n),,drop=FALSE];stopifnot(!anyDuplicated(as.data.frame(p)),all(apply(p,1,function(i)all(sort(i)==seq_len(nn)))))
 for(i in seq_len(n))stopifnot(all(blocks[p[i,]]==blocks));p
}
for(dep in c(5,20,40)){
 md<-m[m$depth_cm==dep,];ps<-list(locality=make_perm(md$locality,18000L+dep),restoration4=make_perm(md$restoration4,18100L+dep))
 for(b in names(ps)){
  name<-paste0('depth',dep,'_within_',b,'.csv');file.copy(file.path(out,'permutations',name),archive)
  write.csv(ps[[b]],file.path(out,'permutations',name),row.names=FALSE)
 }
 for(i in which(vt$depth_cm==dep)){
  key<-paste(vt$layer[i],dep,vt$component[i],sep='_');fit<-readRDS(file.path(out,'models',paste0(key,'.rds')))
  an<-anova(fit,permutations=ps[[vt$permutation_block[i]]],model='reduced',parallel=1)
  stopifnot(abs(vt$F[i]-an$F[1])<1e-10);vt$p_value[i]<-an[1,'Pr(>F)'];vt$n_permutations[i]<-99999L
  fn<-paste0('partition_null_',key,'.csv');file.copy(file.path(out,'permutations',fn),archive)
  write.csv(data.frame(F=as.numeric(attr(an,'F.perm'))),file.path(out,'permutations',fn),row.names=FALSE)
  cat(key,vt$p_value[i],'\n');flush.console()
 }
}
vt$q_BH_within_layer<-ave(vt$p_value,vt$layer,FUN=function(x)p.adjust(x,'BH'))
ix<-vt$layer%in%c('Taxonomy','KO');vt$q_BH_primary[ix]<-p.adjust(vt$p_value[ix],'BH')
vt$q_BH_supplementary<-ifelse(vt$layer=='PFAM',vt$q_BH_within_layer,NA_real_)
vt$display_q<-ifelse(vt$layer=='PFAM',vt$q_BH_supplementary,vt$q_BH_primary)
vt$significance<-ifelse(vt$display_q<.001,'***',ifelse(vt$display_q<.01,'**',ifelse(vt$display_q<.05,'*','')))
write.csv(vt,file.path(out,'partition_tests.csv'),row.names=FALSE,na='');writeLines('COMPLETED',file.path(out,'STATUS.txt'))

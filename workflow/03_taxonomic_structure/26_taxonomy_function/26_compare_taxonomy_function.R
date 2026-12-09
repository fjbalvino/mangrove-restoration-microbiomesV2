#!/usr/bin/env Rscript
# Usage: Rscript 26_compare_taxonomy_function.R KAIJU.tsv METADATA.csv FUNCTIONAL_DIR OUTDIR [LEGACY_TABLES]
# No downloads/installation, no rounded fractional counts, no overwrite.
options(stringsAsFactors=FALSE, warn=1, digits=16)
suppressPackageStartupMessages({library(vegan);library(permute)})
a <- commandArgs(TRUE);stopifnot(length(a)%in%4:5)
out<-a[4];if(file.exists(out))stop('Output exists: ',out)
dir.create(out,recursive=TRUE);dir.create(file.path(out,'models'));dir.create(file.path(out,'permutations'))
writeLines('RUNNING',file.path(out,'STATUS.txt'))
save_tab<-function(x,n)write.csv(x,file.path(out,paste0(n,'.csv')),row.names=FALSE,na='')
STAGES<-c('Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved')
NPERM<-9999L
NPART<-99999L # uniform precision increase for all depth-component tests
m<-read.csv(a[2],check.names=FALSE,colClasses=c(lat_block='character',profile_id='character'))
stopifnot(nrow(m)==51L,!anyDuplicated(m$sample_id))
m$locality<-factor(m$locality,levels=c('Carmen','Cozumel','Tuxpan'))
m$restoration4<-factor(m$restoration4,levels=STAGES)
m$depth_cm<-factor(m$depth_cm,levels=c(5,20,40))
m<-m[order(m$locality,m$profile_id,m$depth_cm),];rownames(m)<-m$sample_id
stopifnot(!anyNA(m[,c('sample_id','profile_id','locality','restoration4','depth_cm','ECI_PC1','seq_filtered_read_pairs')]))
profiles<-split(m,m$profile_id)
stopifnot(length(profiles)==17L,all(vapply(profiles,function(x)nrow(x)==3&&identical(as.character(x$depth_cm),c('5','20','40'))&&length(unique(x$restoration4))==1L&&length(unique(x$locality))==1L,logical(1))))
pm<-m[!duplicated(m$profile_id),c('profile_id','locality','restoration4')]
save_tab(m,'metadata_analysis');save_tab(pm,'profile_metadata')
read_mat<-function(p){
 d<-read.delim(p,check.names=FALSE);ids<-as.character(d[[1]])
 stopifnot(!anyNA(ids),!anyDuplicated(ids),all(nzchar(ids)),setequal(names(d)[-1],m$sample_id))
 x<-t(as.matrix(d[,-1]));colnames(x)<-ids;x<-x[m$sample_id,,drop=FALSE]
 stopifnot(is.numeric(x),all(is.finite(x)),all(x>=0),all(rowSums(x)>0));x
}
tax<-read_mat(a[1]);stopifnot(ncol(tax)==22220L,all(tax==round(tax)),all(colSums(tax)>0))
allx<-comp<-list(Taxonomy=tax);audits<-list();summaries<-list()
for(layer in c('KO','PFAM')){
 x<-read_mat(file.path(a[3],paste0(layer,'_complete_RPK.tsv')))
 cts<-read_mat(file.path(a[3],paste0(layer,'_complete_counts.tsv')))
 stopifnot(identical(dimnames(x),dimnames(cts)),all((x==0)==(cts==0)))
 occ<-colSums(x>0);tot<-colSums(cts);vary<-apply(log1p(x),2,function(z)diff(range(z)))>0
 keep<-occ>=26L&tot>=10&vary
 stopifnot(sum(keep)==if(layer=='KO')7802L else 7190L)
 audits[[layer]]<-data.frame(layer=layer,feature=colnames(x),prevalence=occ,total_fractional_fragments=tot,total_RPK=colSums(x),positive_any=occ>0,composition_retained=keep)
 allx[[layer]]<-x[,occ>0,drop=FALSE];comp[[layer]]<-x[,keep,drop=FALSE]
 save_tab(audits[[layer]],paste0(layer,'_filter_audit'))
}
for(layer in names(allx))summaries[[layer]]<-data.frame(layer=layer,n_samples=51,n_profiles=17,alpha_features=ncol(allx[[layer]]),composition_features=ncol(comp[[layer]]),alpha_zero_fraction=mean(allx[[layer]]==0),composition_zero_fraction=mean(comp[[layer]]==0),minimum_sample_total=min(rowSums(allx[[layer]])),maximum_sample_total=max(rowSums(allx[[layer]])))
save_tab(do.call(rbind,summaries),'input_audit')
clr<-function(x,pseudo=1){z<-log(x+pseudo);z-rowMeans(z)}
compact<-function(z){
 z<-scale(z,center=TRUE,scale=FALSE);g<-tcrossprod(z);ee<-eigen(g,symmetric=TRUE)
 keep<-ee$values>max(ee$values)*1e-12
 y<-sweep(ee$vectors[,keep,drop=FALSE],2,sqrt(ee$values[keep]),'*')
 for(j in seq_len(ncol(y)))if(y[which.max(abs(y[,j])),j]<0)y[,j]<- -y[,j]
 stopifnot(max(abs(tcrossprod(y)-g))<max(1,max(abs(g)))*1e-10)
 rownames(y)<-rownames(z);attr(y,'eigenvalues')<-ee$values[keep];y
}
make_perm<-function(blocks,seed,n=NPERM){
 set.seed(seed);nn<-length(blocks);p<-matrix(integer(),ncol=nn)
 ctl<-how(nperm=n,blocks=blocks,within=Within(type='free'))
 while(nrow(p)<n){
  p<-as.matrix(unique(as.data.frame(rbind(p,shuffleSet(nn,nset=n-nrow(p),control=ctl)))))
  p<-p[apply(p,1,function(i)!all(i==seq_len(nn))),,drop=FALSE]
 }
 p<-p[seq_len(n),,drop=FALSE];stopifnot(!anyDuplicated(as.data.frame(p)))
 for(i in seq_len(n))stopifnot(identical(sort(as.integer(p[i,])),seq_len(nn)),all(blocks[p[i,]]==blocks))
 p
}
expand_profiles<-function(md,pp){
 pmd<-md[!duplicated(md$profile_id),];profile_ix<-match(md$profile_id,pmd$profile_id)
 lookup<-paste(md$profile_id,md$depth_cm)
 p<-t(apply(pp,1,function(ix)match(paste(pmd$profile_id[ix[profile_ix]],md$depth_cm),lookup)))
 for(i in seq_len(nrow(p))){
  stopifnot(!anyNA(p[i,]),all(md$locality[p[i,]]==md$locality),all(md$depth_cm[p[i,]]==md$depth_cm))
  for(g in split(seq_len(nrow(md)),md$profile_id))stopifnot(length(unique(md$profile_id[p[i,g]]))==1)
 };p
}
pa<-make_perm(pm$locality,143L);pb<-expand_profiles(m,make_perm(pm$locality,123L))
save_tab(pa,'permutations/alpha_profiles');save_tab(pb,'permutations/composition_horizons')
depth_perms<-list()
for(dep in c('5','20','40')){
 md<-m[m$depth_cm==dep,];depth_perms[[dep]]<-list(locality=make_perm(md$locality,18000L+as.integer(dep),NPART),restoration4=make_perm(md$restoration4,18100L+as.integer(dep),NPART))
 for(b in names(depth_perms[[dep]]))save_tab(depth_perms[[dep]][[b]],paste0('permutations/depth',dep,'_within_',b))
}
alphas<-alphatest<-emms<-diagnostics<-betas<-dispersions<-vpall<-vptests<-modelsdiag<-list()
for(layer in names(allx)){
 cat('Starting ',layer,'\n');flush.console()
 x<-allx[[layer]];pr<-x/rowSums(x);h<-data.frame(sample_id=m$sample_id,profile_id=m$profile_id,
  q0_richness=rowSums(x>0),q1_exp_shannon=exp(-rowSums(ifelse(pr>0,pr*log(pr),0))),q2_inverse_simpson=1/rowSums(pr^2),log10_filtered_pairs=log10(m$seq_filtered_read_pairs))
 hp<-aggregate(h[,3:6],list(profile_id=h$profile_id),mean);hp<-merge(pm,hp,by='profile_id',sort=FALSE);hp<-hp[match(pm$profile_id,hp$profile_id),]
 save_tab(h,paste0(layer,'_hill_samples'));save_tab(hp,paste0(layer,'_hill_profiles'))
 alphas[[layer]]<-hp
 for(sensitivity in c(FALSE,TRUE))for(metric in names(h)[3:5]){
  redrhs<-if(sensitivity)'locality + log10_filtered_pairs' else 'locality'
  xr<-model.matrix(as.formula(paste('~',redrhs)),hp);xf<-model.matrix(as.formula(paste('~',redrhs,'+ restoration4')),hp)
  q0<-qr(xr);q1<-qr(xf);stopifnot(q1$rank==ncol(xf));y<-hp[[metric]];fit0<-qr.fitted(q0,y);res0<-qr.resid(q0,y)
  df1<-q1$rank-q0$rank;df2<-length(y)-q1$rank
  stat<-function(y)((sum(qr.resid(q0,y)^2)-sum(qr.resid(q1,y)^2))/df1)/(sum(qr.resid(q1,y)^2)/df2)
  f<-stat(y);null<-apply(pa,1,function(i)stat(fit0+res0[i]));role<-if(sensitivity)'filtered_pairs_adjustment' else 'primary'
  key<-paste(layer,metric,role,sep='_')
  alphatest[[key]]<-data.frame(layer=layer,response=metric,role=role,F=f,df_num=df1,df_den=df2,p_value=(1+sum(null>=f-1e-12))/(nrow(pa)+1),n_permutations=nrow(pa))
  save_tab(data.frame(F=null),paste0('permutations/alpha_null_',key))
  if(!sensitivity){
   fit<-lm(reformulate(c('locality','restoration4'),metric),hp)
   grid<-expand.grid(locality=levels(hp$locality),restoration4=STAGES)
   grid$locality<-factor(grid$locality,levels=levels(hp$locality));grid$restoration4<-factor(grid$restoration4,levels=STAGES)
   des<-model.matrix(delete.response(terms(fit)),grid,contrasts.arg=fit$contrasts)
   emms[[key]]<-do.call(rbind,lapply(STAGES,function(stage){
    v<-colMeans(des[grid$restoration4==stage,,drop=FALSE]);estimate<-as.numeric(v%*%coef(fit));se<-sqrt(as.numeric(t(v)%*%vcov(fit)%*%v));ci<-qt(.975,df.residual(fit))*se
    data.frame(layer=layer,response=metric,restoration4=stage,estimate=estimate,standard_error=se,conf_low=estimate-ci,conf_high=estimate+ci)
   }))
   diagnostics[[key]]<-data.frame(layer=layer,response=metric,profile_id=hp$profile_id,fitted=fitted(fit),residual=residuals(fit),standardized_residual=rstandard(fit),leverage=hatvalues(fit),cooks_distance=cooks.distance(fit))
  }
 }
 z<-clr(comp[[layer]]);y<-compact(z);d<-dist(y)
 stopifnot(max(abs(as.numeric(d)-as.numeric(dist(z))))<1e-7)
 fit<-rda(y~restoration4+Condition(locality+depth_cm),data=m)
 an<-anova(fit,permutations=pb,model='reduced',parallel=1)
 ad<-adonis2(d~locality+depth_cm+restoration4,data=m,permutations=pb,by='margin')
 stopifnot(abs(ad$F[3]-an$F[1])<1e-8,abs(ad[3,'Pr(>F)']-an[1,'Pr(>F)'])<1e-12)
 betas[[layer]]<-data.frame(layer=layer,n_features=ncol(comp[[layer]]),df_num=an$Df[1],df_den=an$Df[2],F=an$F[1],R2_total=ad$R2[3],R2_partial=fit$CCA$tot.chi/(fit$CCA$tot.chi+fit$CA$tot.chi),p_value=an[1,'Pr(>F)'],n_permutations=nrow(pb))
 bd<-betadisper(d,m$restoration4,type='median',bias.adjust=TRUE)
 b<-permutest(bd,permutations=pb)$tab
 dispersions[[layer]]<-data.frame(layer=layer,F=b$F[1],p_value=b[1,'Pr(>F)'],df_num=b$Df[1],df_den=b$Df[2])
 save_tab(data.frame(sample_id=m$sample_id,distance=bd$distances),paste0(layer,'_dispersion_distances'))
 eig<-attr(y,'eigenvalues');save_tab(data.frame(axis=seq_along(eig),eigenvalue=eig,variance_fraction=eig/sum(eig)),paste0(layer,'_pcoa_eigenvalues'))
 save_tab(data.frame(m[,c('sample_id','profile_id','locality','restoration4','depth_cm')],PCoA1=y[,1],PCoA2=y[,2]),paste0(layer,'_pcoa'))
 save_tab(data.frame(F=as.numeric(attr(an,'F.perm'))),paste0('permutations/composition_null_',layer))
 saveRDS(list(composition=fit,adonis=ad,dispersion=bd),file.path(out,'models',paste0(layer,'_global.rds')))
 for(dep in c('5','20','40')){
  md<-m[m$depth_cm==dep,];yy<-z[m$depth_cm==dep,,drop=FALSE];yc<-compact(yy)
  vp<-varpart(yc,~restoration4,~ECI_PC1,~locality,data=md);tb<-as.data.frame(vp$part$indfract)
  vpall[[paste(layer,dep)]]<-data.frame(layer=layer,depth_cm=as.integer(dep),fraction=rownames(tb),tb,check.names=FALSE)
  full<-model.matrix(~restoration4+ECI_PC1+locality,md);stopifnot(qr(full)$rank==8L)
  modelsdiag[[paste(layer,dep)]]<-data.frame(layer=layer,depth_cm=as.integer(dep),rank=qr(full)$rank,residual_df=nrow(md)-qr(full)$rank,max_leverage=max(rowSums(qr.Q(qr(full))^2)))
  for(term in c('restoration4','ECI_PC1','locality')){
   nuisance<-setdiff(c('restoration4','ECI_PC1','locality'),term)
   f<-as.formula(paste('yc ~',term,'+ Condition(',paste(nuisance,collapse='+'),')'))
   fit<-rda(f,data=md);block<-if(term=='locality')'restoration4' else 'locality'
   an<-anova(fit,permutations=depth_perms[[dep]][[block]],model='reduced',parallel=1)
   adj<-RsquareAdj(fit)$adj.r.squared
   stopifnot(abs(adj-tb$Adj.R.square[match(term,c('restoration4','ECI_PC1','locality'))])<1e-10)
   key<-paste(layer,dep,term,sep='_')
   vptests[[key]]<-data.frame(layer=layer,depth_cm=as.integer(dep),component=term,unique_adjusted_R2=adj,percentage_total_variation=100*adj,df_num=an$Df[1],df_den=an$Df[2],F=an$F[1],p_value=an[1,'Pr(>F)'],permutation_block=block,n_permutations=NPART)
   save_tab(data.frame(F=as.numeric(attr(an,'F.perm'))),paste0('permutations/partition_null_',key))
   saveRDS(fit,file.path(out,'models',paste0(key,'.rds')))
  }
 }
 cat('Finished ',layer,'\n');flush.console()
}
adjust<-function(t,kind){
 t$q_BH_within_layer<-ave(t$p_value,t$layer,FUN=function(x)p.adjust(x,'BH'))
 t$q_BH_primary<-NA_real_;ix<-t$layer%in%c('Taxonomy','KO');t$q_BH_primary[ix]<-p.adjust(t$p_value[ix],'BH')
 t$q_BH_supplementary<-ifelse(t$layer=='PFAM',t$q_BH_within_layer,NA_real_);t
}
at<-do.call(rbind,alphatest);at<-do.call(rbind,lapply(split(at,at$role),function(x)adjust(x,'alpha')))
bt<-adjust(do.call(rbind,betas),'composition');dt<-adjust(do.call(rbind,dispersions),'dispersion');vt<-adjust(do.call(rbind,vptests),'partition')
vt$display_q<-ifelse(vt$layer=='PFAM',vt$q_BH_supplementary,vt$q_BH_primary)
vt$significance<-ifelse(vt$display_q<.001,'***',ifelse(vt$display_q<.01,'**',ifelse(vt$display_q<.05,'*','')))
vt$nonnegative<-pmax(vt$unique_adjusted_R2,0);vt$relative_unique_share_percent<-ave(vt$nonnegative,interaction(vt$layer,vt$depth_cm),FUN=function(v)if(sum(v)>0)100*v/sum(v) else NA_real_)
save_tab(at,'hill_tests');save_tab(do.call(rbind,emms),'hill_adjusted_means');save_tab(do.call(rbind,diagnostics),'hill_diagnostics')
save_tab(bt,'composition_tests');save_tab(dt,'dispersion_tests');save_tab(vt,'partition_tests');save_tab(do.call(rbind,vpall),'partition_all_fractions');save_tab(do.call(rbind,modelsdiag),'partition_design_diagnostics')

# Sensitivity affects representation, never selects a favourable primary test.
sens<-list();lopo<-list()
for(layer in names(comp)){
 for(s in c('pseudocount_0.5','pseudocount_2','full_repertoire','common_occurrence26','sample_total_scaled')){
  x<-switch(s,full_repertoire=allx[[layer]],common_occurrence26=allx[[layer]][,colSums(allx[[layer]]>0)>=26,drop=FALSE],comp[[layer]])
  if(s=='sample_total_scaled')x<-x/rowSums(x)*median(rowSums(x))
  pseudo<-switch(s,pseudocount_0.5=.5,pseudocount_2=2,1);yy<-compact(clr(x,pseudo))
  fit<-rda(yy~restoration4+Condition(locality+depth_cm),data=m);an<-anova(fit,permutations=pb,model='reduced')
  sens[[paste(layer,s)]]<-data.frame(layer=layer,sensitivity=s,n_features=ncol(x),F=an$F[1],R2_total=fit$CCA$tot.chi/fit$tot.chi,p_value=an[1,'Pr(>F)'])
 }
 for(j in seq_len(nrow(pm))){
  ix<-m$profile_id!=pm$profile_id[j];md<-m[ix,];pmd<-md[!duplicated(md$profile_id),]
  p<-expand_profiles(md,make_perm(pmd$locality,223L+j,n=999L));yy<-compact(clr(comp[[layer]][ix,,drop=FALSE]))
  fit<-rda(yy~restoration4+Condition(locality+depth_cm),data=md);an<-anova(fit,permutations=p,model='reduced')
  lopo[[paste(layer,j)]]<-data.frame(layer=layer,omitted_profile=pm$profile_id[j],omitted_stage=pm$restoration4[j],F=an$F[1],R2_total=fit$CCA$tot.chi/fit$tot.chi,p_value=an[1,'Pr(>F)'],n_permutations=999L)
 }
}
save_tab(do.call(rbind,sens),'composition_sensitivity');save_tab(do.call(rbind,lopo),'leave_one_profile_out')
if(length(a)==5){
 old<-read.csv(file.path(a[5],'kaiju_hill_samples.csv'));now<-read.csv(file.path(out,'Taxonomy_hill_samples.csv'));old<-old[match(now$sample_id,old$sample_id),]
 for(metric in c('q0_richness','q1_exp_shannon','q2_inverse_simpson'))stopifnot(max(abs(old[[metric]]-now[[metric]]))<1e-7)
 oldb<-read.csv(file.path(a[5],'kaiju_full_composition.csv'));oldb<-oldb[oldb$term=='restoration4',];newb<-bt[bt$layer=='Taxonomy',]
 stopifnot(abs(oldb$F-newb$F)<1e-7,abs(oldb$R2-newb$R2_total)<1e-10)
 oldm<-read.csv(file.path(a[5],'metadata_analysis.csv'));oldm<-oldm[match(m$sample_id,oldm$sample_id),]
 save_tab(data.frame(sample_id=m$sample_id,previous_ECI_PC1=oldm$ECI_PC1,current_ECI_PC1=m$ECI_PC1),'legacy_ECI_audit')
 oldv<-read.csv(file.path(a[5],'kaiju_full_varpart.csv'));newv<-vt[vt$layer=='Taxonomy',]
 cmp<-merge(oldv[,c('depth_cm','component','percentage_total_variation')],newv[,c('depth_cm','component','percentage_total_variation')],by=c('depth_cm','component'),suffixes=c('_previous_ECI','_current_ECI'));save_tab(cmp,'legacy_partition_comparison')
}
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
writeLines('COMPLETED',file.path(out,'STATUS.txt'));print(bt);print(at[at$role=='primary',]);print(vt)

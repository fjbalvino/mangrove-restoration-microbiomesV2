#!/usr/bin/env Rscript
# Profile-level tests; requires vegan and permute. No individual-horizon pseudo-replication.
options(stringsAsFactors=FALSE,digits=16,warn=1)
suppressPackageStartupMessages({library(vegan);library(permute)})
args<-commandArgs(TRUE);stopifnot(length(args)%in%c(1L,2L));out<-args[1]
if(file.exists(file.path(out,'22_tests_STATUS.txt')))stop('Tests already initiated in this directory')
writeLines('RUNNING',file.path(out,'22_tests_STATUS.txt'))
read<-function(n)read.csv(file.path(out,n),check.names=FALSE)
write<-function(x,n)write.csv(x,file.path(out,n),row.names=FALSE)
m<-read('22_design_17.csv');m51<-read('22_design_51.csv')
stages<-c('Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved')
factorize<-function(d){d$locality<-factor(d$locality,levels=c('Carmen','Cozumel','Tuxpan'));d$restoration4<-factor(d$restoration4,levels=stages);d}
m<-factorize(m);m51<-factorize(m51);m51$depth<-factor(m51$depth_cm,levels=c(5,20,40))
stopifnot(nrow(m)==17,nrow(m51)==51,!anyDuplicated(m$profile_id))
getmatrix<-function(n,ids,idcol){d<-read(n);stopifnot(identical(d[[idcol]],ids));as.matrix(d[setdiff(names(d),idcol)])}
Y<-getmatrix('22_sediment_profile_means_17.csv',m$profile_id,'profile_id')
L<-getmatrix('22_landscape_z_17.csv',m$profile_id,'profile_id')
Z<-getmatrix('22_sediment_z_51.csv',m51$sample_id,'sample_id')
B<-if(length(args)==2L)as.integer(args[2]) else 99999L
stopifnot(B>0,B<155520L)
makep<-function(blocks,seed){
 set.seed(seed);p<-matrix(integer(),ncol=length(blocks));ctl<-how(nperm=B,blocks=blocks,within=Within(type='free'))
 while(nrow(p)<B){
  p<-rbind(p,shuffleSet(length(blocks),nset=B-nrow(p),control=ctl));p<-as.matrix(unique(as.data.frame(p)))
  p<-p[apply(p,1,function(x)!all(x==seq_along(blocks))),,drop=FALSE]
 }
 p<-p[seq_len(B),,drop=FALSE]
 stopifnot(!anyDuplicated(as.data.frame(p)))
 for(i in seq_len(B))stopifnot(all(sort(p[i,])==seq_along(blocks)),all(blocks[p[i,]]==blocks))
 p
}
Pstage<-makep(m$locality,22001L);Ploc<-makep(m$restoration4,22002L)
write(Pstage,'22_permutations_stage_within_locality.csv');write(Ploc,'22_permutations_locality_within_stage.csv')
design<-model.matrix(~locality+restoration4,m);stopifnot(qr(design)$rank==7L)
write(data.frame(n_profiles=17,full_model_rank=7,residual_df=10,max_leverage=max(rowSums(qr.Q(qr(design))^2))), '22_design_diagnostics.csv')
fit_test<-function(y,md,term,condition,p,key,save=TRUE){
 form<-as.formula(paste('y ~',term,'+ Condition(',condition,')'))
 fit<-rda(form,data=md);a<-anova(fit,permutations=p,model='reduced',parallel=1)
 null<-as.numeric(attr(a,'F.perm'));stopifnot(length(null)==nrow(p))
 pcheck<-(1+sum(null>=a$F[1]-sqrt(.Machine$double.eps)))/(nrow(p)+1)
 stopifnot(abs(pcheck-a[1,'Pr(>F)'])<1e-12)
 ci<-binom.test(round(a[1,'Pr(>F)']*(nrow(p)+1)-1),nrow(p))$conf.int
 if(save){saveRDS(fit,file.path(out,paste0('22_model_',key,'.rds')));write(data.frame(iteration=seq_along(null),F=null),paste0('22_null_',key,'.csv'))}
 data.frame(test=key,term=term,condition=condition,n=nrow(md),df_num=a$Df[1],df_den=a$Df[2],pseudo_F=a$F[1],
  R2_total=fit$CCA$tot.chi/fit$tot.chi,R2_partial=fit$CCA$tot.chi/(fit$CCA$tot.chi+fit$CA$tot.chi),
  unique_adjusted_R2=RsquareAdj(fit)$adj.r.squared,p_value=a[1,'Pr(>F)'],permutations=nrow(p),MC_interval_low=ci[1],MC_interval_high=ci[2],
  permutation_scheme=if(term=='locality')'profiles within restoration stage' else 'profiles within locality',permutation_model='reduced')
}
primary<-rbind(fit_test(Y,m,'restoration4','locality',Pstage,'sediment_stage'),fit_test(Y,m,'locality','restoration4',Ploc,'sediment_locality'),
 fit_test(L,m,'restoration4','locality',Pstage,'landscape_stage'),fit_test(L,m,'locality','restoration4',Ploc,'landscape_locality'))
primary$p_Holm_4<-p.adjust(primary$p_value,'holm');write(primary,'22_primary_tests.csv');print(primary[,c('test','pseudo_F','R2_total','p_value','p_Holm_4')])
# Nuisance-adjusted dispersion diagnostic: median + small-group bias correction.
dispersions<-list();distrows<-list()
for(domain in c('sediment','landscape'))for(term in c('restoration4','locality')){
 y<-if(domain=='sediment')Y else L;nuis<-if(term=='restoration4')'locality' else 'restoration4'
 q<-qr.Q(qr(model.matrix(reformulate(nuis),m)));res<-y-q%*%crossprod(q,y)
 bd<-betadisper(dist(res),m[[term]],type='median',bias.adjust=TRUE)
 pp<-permutest(bd,permutations=if(term=='restoration4')Pstage else Ploc,pairwise=FALSE)
 key<-paste(domain,term,sep='_');dispersions[[key]]<-data.frame(domain=domain,group=term,nuisance=nuis,F=pp$tab$F[1],p_value=pp$tab[1,'Pr(>F)'],type='spatial median, bias adjusted',n=17)
 distrows[[key]]<-data.frame(profile_id=m$profile_id,domain=domain,grouping=term,group=as.character(m[[term]]),distance=bd$distances)
}
dd<-do.call(rbind,dispersions);dd$p_Holm_4<-p.adjust(dd$p_value,'holm');write(dd,'22_dispersion_tests.csv');write(do.call(rbind,distrows),'22_dispersion_distances.csv')
# Prespecified depth-specific stage tests are secondary, not interaction tests.
dep<-list()
for(depth in c(5,20,40)){
 rows<-which(m51$depth_cm==depth);stopifnot(identical(m51$profile_id[rows],m$profile_id))
 z<-fit_test(Z[rows,,drop=FALSE],m,'restoration4','locality',Pstage,paste0('depth_',depth));z$depth_cm<-depth;dep[[as.character(depth)]]<-z
}
d<-do.call(rbind,dep);d$p_Holm_3<-p.adjust(d$p_value,'holm');write(d,'22_depth_specific_stage_tests.csv')
# Whole-profile permutation preserves the three depths in each plot.
P51<-t(vapply(seq_len(nrow(Pstage)),function(i){
 source_profile<-m$profile_id[Pstage[i,match(m51$profile_id,m$profile_id)]]
 match(paste(source_profile,m51$depth_cm),paste(m51$profile_id,m51$depth_cm))
},integer(51)))
for(i in seq_len(nrow(P51))){stopifnot(all(m51$locality[P51[i,]]==m51$locality),all(m51$depth_cm[P51[i,]]==m51$depth_cm))}
write(P51,'22_permutations_whole_profiles_51.csv')
sens<-list(fit_test(Z,m51,'restoration4','locality + depth',P51,'whole_profiles_51'))
for(name in c('raw','log1p','no_temperature')){
 y<-getmatrix(paste0('22_sensitivity_',name,'_profiles.csv'),m$profile_id,'profile_id')
 sens[[name]]<-fit_test(y,m,'restoration4','locality',Pstage,paste0('sensitivity_',name))
}
write(do.call(rbind,sens),'22_stage_sensitivity.csv')
# Resolve the locality/date confounding question with the same fixed permutation set.
y_no_temp<-getmatrix('22_sensitivity_no_temperature_profiles.csv',m$profile_id,'profile_id')
write(fit_test(y_no_temp,m,'locality','restoration4',Ploc,'sensitivity_locality_no_temperature'),'22_locality_sensitivity.csv')
# Leave-one-profile-out effect magnitudes; retain the original transformation.
loo<-list()
for(i in seq_len(nrow(m))){
 md<-m[-i,];y<-Y[-i,,drop=FALSE];fit<-rda(y~restoration4+Condition(locality),data=md)
 loo[[i]]<-data.frame(omitted=m$profile_id[i],locality=as.character(m$locality[i]),stage=as.character(m$restoration4[i]),
  R2_total=fit$CCA$tot.chi/fit$tot.chi,unique_adjusted_R2=RsquareAdj(fit)$adj.r.squared,
  F=(fit$CCA$tot.chi/fit$CCA$qrank)/(fit$CA$tot.chi/(nrow(md)-qr(model.matrix(~locality+restoration4,md))$rank)))
}
write(do.call(rbind,loo),'22_leave_one_profile_out.csv')
# Exploratory variable screen: all 20 variables, one multiplicity family.
variable<-list();adjusted<-list();effect<-list()
for(domain in c('sediment','landscape')){
 y<-if(domain=='sediment')Y else L
 for(v in colnames(y)){
  r<-fit_test(y[,v,drop=FALSE],m,'restoration4','locality',Pstage,paste0('variable_',v),FALSE);r$variable<-v;r$domain<-domain;variable[[v]]<-r
  lmfit<-lm(y[,v]~locality+restoration4,data=m)
  nd<-expand.grid(locality=levels(m$locality),restoration4=stages);nd$locality<-factor(nd$locality,levels=levels(m$locality));nd$restoration4<-factor(nd$restoration4,levels=stages)
  pred<-predict(lmfit,newdata=nd);means<-tapply(pred,nd$restoration4,mean)
  adjusted[[v]]<-data.frame(variable=v,domain=domain,stage=names(means),adjusted_mean=as.numeric(means),relative_to_conserved=as.numeric(means-means['Conserved']))
 }
}
vv<-do.call(rbind,variable);vv$q_BH_20<-p.adjust(vv$p_value,'BH');write(vv,'22_variable_stage_tests.csv');write(do.call(rbind,adjusted),'22_stage_adjusted_means.csv')
# Independent R reconstruction of the primary PCA geometry.
pc<-prcomp(Z,center=TRUE,scale.=FALSE);scores<-read('22_sediment_51_scores.csv')
err<-vapply(seq_len(ncol(Z)),function(k)min(max(abs(pc$x[,k]-scores[[paste0('PC',k)]])),max(abs(pc$x[,k]+scores[[paste0('PC',k)]]))),0)
var<-read('22_sediment_51_variance.csv');stopifnot(max(err)<1e-8,max(abs(pc$sdev^2/sum(pc$sdev^2)-var$fraction))<1e-10)
write(data.frame(axis=paste0('PC',seq_along(err)),max_score_error_sign_equivalent=err),'22_R_PCA_validation.csv')
capture.output(sessionInfo(),file=file.path(out,'22_R_sessionInfo.txt'))
writeLines('COMPLETED',file.path(out,'22_tests_STATUS.txt'))
cat('COMPLETED primary, diagnostic and prespecified secondary/sensitivity tests\n')

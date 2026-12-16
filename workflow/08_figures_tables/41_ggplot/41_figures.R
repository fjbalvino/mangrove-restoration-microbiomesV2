#!/usr/bin/env Rscript
# Render publication panels from unrounded results. No model fitting or digitisation.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, dir.exists(args[1]), !file.exists(args[2]))
out <- args[2]
dir.create(out, recursive=TRUE)
set.seed(410)
options(warn=1)
inputs <- character()
read <- function(name) {
  f <- file.path(args[1],name)
  stopifnot(file.exists(f))
  inputs <<- union(inputs, f)
  if (endsWith(name,"tsv")) read.delim(f) else read.csv(f)
}
saveplot <- function(p,id,w,h) {
  base <- file.path(out,paste0("Figure_",id))
  for (ext in c("pdf","png","svg")) {
    dev <- switch(ext,pdf=grDevices::cairo_pdf,png=ragg::agg_png,svg=svglite::svglite)
    ggsave(paste0(base,".",ext),p,width=w,height=h,device=dev,dpi=450,bg="white")
  }
}
ink <- "#193447"
site <- c(Carmen="#087F8C",Cozumel="#C36021",Tuxpan="#6851A0")
stage <- c(Degraded="#D74A49",Early="#EEA04B",Intermediate="#E9CD58",Advanced="#59AC84",Conserved="#397BB1")
dircols <- c(Lower="#28699A",Higher="#687887")
gain <- c(Closer="#006F63",Variable="#DAE3E7",Farther="#B54B19")
sites <- names(site)
st <- function(x) factor(sub(" restoration$","",x),names(stage))
theme_set(theme_minimal(base_family="DejaVu Sans",base_size=10)+
  theme(text=element_text(colour=ink),axis.text=element_text(colour=ink,size=8.4),
        plot.title=element_text(face="bold",size=11.2,margin=margin(b=6)),
        plot.title.position="plot",plot.subtitle=element_text(size=8.5),
        legend.position="bottom",legend.title=element_blank(),legend.text=element_text(size=8.4),
        legend.key.height=unit(3.5,"mm"),legend.spacing.x=unit(2,"mm"),
        strip.text=element_text(face="bold",size=9,colour=ink),
        strip.background=element_rect(fill="#EAF1F4",colour=NA),
        panel.grid.minor=element_blank(),panel.grid.major=element_line(linewidth=.26,colour="#DFE7EC"),
        plot.margin=margin(6,7,6,7)))
point_scales <- list(scale_shape_manual(values=c(Carmen=21,Cozumel=22,Tuxpan=24)),
  scale_fill_manual(values=stage),guides(fill=guide_legend(override.aes=list(shape=21,size=3)),
  shape=guide_legend(override.aes=list(fill="grey85",size=3))))
# Same descriptive 68% normal contours as analyses 23 and 26.
# Use sample covariance and a 2-df chi-square radius even for n = 3.
# These are not confidence regions for group means.
contours <- function(x, y, group, palette) {
  xy <- cbind(x,y)
  stopifnot(is.factor(group), !anyNA(group), all(is.finite(xy)),
            identical(levels(group),names(palette)),all(table(group)>=3))
  angle <- seq(0,2*pi,length.out=241)
  unit_circle <- cbind(cos(angle),sin(angle))
  r2 <- qchisq(.68,df=2)
  paths <- lapply(levels(group),function(g) {
    z <- xy[group==g,,drop=FALSE]
    mu <- colMeans(z)
    S <- cov(z)
    pts <- sweep(sqrt(r2)*unit_circle %*% chol(S),2,mu,"+")
    stopifnot(max(abs(mahalanobis(pts,mu,S)-r2))<1e-7)
    data.frame(u=pts[,1],v=pts[,2],group=g)
  })
  path <- do.call(rbind,paths)
  edge <- palette
  if ("Intermediate" %in% names(edge)) edge["Intermediate"] <- "#B89417"
  list(geom_polygon(data=path,aes(u,v,group=group,fill=group),inherit.aes=FALSE,
                    colour=NA,alpha=.095,show.legend=FALSE),
       geom_path(data=path,aes(u,v,group=group,colour=group),inherit.aes=FALSE,
                 linewidth=.51,alpha=.94,show.legend=FALSE),
       scale_colour_manual(values=edge,guide="none"))
}
# 1. Two distinct PCA geometries. Vectors are correlations with residual scores.
axis_label <- function(axes,v) sprintf("%s (%.1f%%)",axes,100*v[1:2])
loadings <- read("22_sediment_locality_adjusted_loadings.csv")
vars <- c(temperature_c="Temperature",salinity_ups="Salinity",ph="pH",redox_shallow_mv="Redox",
          n_no2_umol_l="Nitrite",n_no3_umol_l="Nitrate",n_nh4plus_umol_l="Ammoniacal N",
          p_po4_3_umol_l="Phosphate",s_2_umol="Sulfide")
loadings$label <- factor(vars[loadings$variable],rev(vars))
vec <- reshape(loadings[,c("axis","label","correlation")],idvar="label",timevar="axis",direction="wide")
vec$x <- 2*vec$correlation.PC1
vec$y <- 2*vec$correlation.PC2
pca <- function(key,adjusted) {
  x <- read(paste0("22_sediment_",key,"_scores.csv"))
  stopifnot(nrow(x)==17,!anyDuplicated(x$profile_id))
  ax <- axis_label(c("PC1","PC2"),read(paste0("22_sediment_",key,"_variance.csv"))$fraction)
  x$group <- if(adjusted) st(x$restoration4) else factor(x$locality,sites)
  centers <- aggregate(cbind(PC1,PC2)~group,x,mean)
  p <- ggplot(x,aes(PC1,PC2))+geom_hline(yintercept=0,colour="grey68",linewidth=.3)+
    geom_vline(xintercept=0,colour="grey68",linewidth=.3)+
    contours(x$PC1,x$PC2,x$group,if(adjusted) stage else site)+
    geom_point(aes(fill=group,shape=locality),size=3,colour=ink,stroke=.38)+
    geom_point(data=centers,aes(fill=group),shape=23,colour=ink,size=4.1,stroke=.8)+
    labs(x=ax[1],y=ax[2])+coord_equal()
  if (!adjusted) return(p+scale_fill_manual(values=site,guide="none")+
    scale_shape_manual(values=c(21,22,24),guide=guide_legend(override.aes=list(fill=unname(site))))+
    ggtitle("A   Sediment variation among localities"))
  p+point_scales+geom_segment(data=vec,aes(x=0,y=0,xend=x,yend=y),inherit.aes=FALSE,
    arrow=arrow(length=unit(1.5,"mm")),linewidth=.34,colour="#485F72")+
    geom_label_repel(data=vec,aes(x,y,label=label),inherit.aes=FALSE,size=2.75,
    label.size=0,label.padding=unit(.11,"lines"),box.padding=.24,max.overlaps=Inf,
    min.segment.length=0,segment.colour="#657886",nudge_x=sign(vec$x)*.64,seed=41)+
    ggtitle("B   Restoration stages after removing locality means")
}
# C: retain separate correlations for each ordination, including PC3.
raw_loadings <- read("22_sediment_profiles_loadings.csv")
raw_loadings$label <- factor(vars[raw_loadings$variable],rev(vars))
pca_cor <- rbind(transform(raw_loadings, model="A   PCA of profile means"),
                 transform(loadings, model="B   Locality-adjusted PCA"))
pca_cor <- subset(pca_cor, axis %in% paste0("PC",1:3))
stopifnot(all(table(pca_cor$model,pca_cor$label,pca_cor$axis)==1),
          nrow(pca_cor)==54, !anyNA(pca_cor$label), all(abs(pca_cor$correlation)<=1))
pc <- ggplot(pca_cor,aes(axis,label,fill=correlation))+
  geom_tile(colour="white",linewidth=.55)+
  geom_text(aes(label=sprintf("%+.2f",correlation),colour=abs(correlation)>.68),size=3.15)+
  facet_grid(.~model)+scale_colour_manual(values=c("FALSE"=ink,"TRUE"="white"),guide="none")+
  scale_fill_gradient2(low="#AC4828",mid="#F8FAFA",high="#146385",limits=c(-1,1),
    breaks=c(-1,-.5,0,.5,1),guide=guide_colourbar(barwidth=unit(48,"mm"),barheight=unit(3,"mm")))+
  scale_x_discrete(position="top",expand=c(0,0))+scale_y_discrete(expand=c(0,0))+
  labs(x=NULL,y=NULL,title="C   Correlations between sediment variables and PCA axes")+
  theme(panel.grid=element_blank(),strip.placement="outside",panel.spacing=unit(4,"mm"))
side <- theme(legend.position="right",legend.box="vertical",legend.text=element_text(size=8.5))
pa <- pca("profiles",FALSE)+ggtitle("A   Sediment variation by locality")+side
pb <- pca("locality_adjusted",TRUE)+ggtitle("B   Restoration stages after removing locality means")+
  guides(shape="none",fill=guide_legend(ncol=1,override.aes=list(shape=21,size=3)))+side
saveplot((pa/pb/pc)+plot_layout(heights=c(1,1,1.14)),1,7.65,9.55)
# 2. Use the final 99,999-permutation partition, not the initial run.
hill <- subset(read("hill_adjusted_means.csv"),response=="q1_exp_shannon")
ht <- subset(read("hill_tests.csv"),response=="q1_exp_shannon" & role=="primary")
ct <- read("composition_tests.csv")
pt <- read("partition_tests.csv")
stopifnot(all(pt$n_permutations==99999),all(ct$n_features[1:2]==c(22220,7802)))
layers <- c(Taxonomy="Kaiju species",KO="KEGG orthologues")
div <- ord <- dep <- list()
for (k in names(layers)) {
  raw <- read(paste0(k,"_hill_profiles.csv"))
  adj <- subset(hill,layer==k)
  stopifnot(nrow(raw)==17,nrow(adj)==5)
  div[[k]] <- ggplot(raw,aes(st(restoration4),q1_exp_shannon))+
    geom_point(position=position_jitter(width=.11,height=0,seed=41),colour="#7D8D99",size=1.65)+
    geom_errorbar(data=adj,aes(y=estimate,ymin=conf_low,ymax=conf_high),width=.14,linewidth=.45)+
    geom_point(data=adj,aes(y=estimate,fill=st(restoration4)),shape=23,size=3.1)+
    scale_fill_manual(values=stage,guide="none")+scale_x_discrete(labels=c("Deg.","Early","Inter.","Adv.","Cons."))+
    labs(title=paste(if(k=="Taxonomy") "A  " else "",layers[k]),
         subtitle=sprintf("Diversity by stage    q = %.3f",ht$q_BH_primary[ht$layer==k]),x=NULL,y="Exp. Shannon")
  d <- read(paste0(k,"_pcoa.csv"))
  ax <- axis_label(c("PCoA1","PCoA2"),read(paste0(k,"_pcoa_eigenvalues.csv"))$variance_fraction)
  stopifnot(nrow(d)==51,all(table(d$profile_id)==3))
  m <- subset(ct,layer==k)
  p <- ggplot(d,aes(PCoA1,PCoA2,shape=locality,fill=st(restoration4)))+
    point_scales+labs(x=ax[1],y=ax[2])
  samples <- geom_point(size=2.45,colour=ink,stroke=.34,alpha=.91)
  ord[[k]] <- p+contours(d$PCoA1,d$PCoA2,st(d$restoration4),stage)+samples+coord_equal()+labs(title=paste(if(k=="Taxonomy") "B  " else "",layers[k]),
    subtitle=sprintf("Stage    R² = %.3f     q = %.3f",m$R2_total,m$q_BH_primary))
  dep[[k]] <- p+samples+facet_grid(depth_cm~.,labeller=labeller(depth_cm=function(x) paste(x,"cm")))+
    labs(title=layers[k])
}
part <- subset(pt,layer %in% names(layers))
part$layer <- factor(part$layer,names(layers),layers)
part$component <- factor(part$component,c("locality","ECI_PC1","restoration4"),c("Locality","Environment","Stage"))
part$y <- 4*(3-match(part$depth_cm,c(5,20,40)))+as.numeric(part$component)
pc <- ggplot(part,aes(percentage_total_variation,y,fill=component))+
  geom_vline(xintercept=0,linewidth=.35)+geom_col(orientation="y",width=.73)+
  geom_text(aes(label=sprintf("%.1f%s",percentage_total_variation,ifelse(display_q<.05,"*","")),
    hjust=ifelse(percentage_total_variation<0,1.1,-.1)),size=2.65)+
  scale_y_continuous(breaks=c(2,6,10),labels=c("40 cm","20 cm","5 cm"))+
  scale_x_continuous(limits=c(-10,37))+facet_wrap(~layer)+
  scale_fill_manual(values=c("#425D8D","#B26C39","#238A83"),guide=guide_legend(reverse=TRUE))+
  labs(title="C   Unique contributions by depth",x="Adjusted fraction of total variation (%)",y=NULL)
saveplot((wrap_plots(div,nrow=1)/wrap_plots(ord,nrow=1,guides="collect")/pc+
  plot_layout(heights=c(1,1.54,1.22))) & theme(legend.position="bottom"),2,8.4,9.4)
saveplot(wrap_plots(dep,nrow=1,guides="collect") & theme(legend.position="bottom"),"S12",8.4,8.2)
# 3. One test per KO. Expand cycle memberships only after the Holm screen.
hab <- read("A_habitat.tsv")
test <- subset(read("profundidad_437_sensibilidades.tsv"),variant=="primary")
catko <- subset(read("01_cobertura_KO.csv"),as.logical(elegible))
stopifnot(nrow(test)==437,!anyDuplicated(test$KO),setequal(test$KO,catko$KO),
          sum(test$p_Holm_437<.05)==56,sum(test$p_Holm_437<.05 & test$mediana_log2<0)==55)
cycles <- strsplit(catko$ciclos,";",fixed=TRUE)
dots <- merge(test,data.frame(KO=rep(catko$KO,lengths(cycles)),cycle=unlist(cycles)),by="KO")
dots$y <- match(dots$cycle,c("CH4_C1","P","S","N","C"))
dots$direction <- ifelse(dots$mediana_log2<0,"Lower","Higher")
dots$pass <- dots$p_Holm_437<.05
med <- aggregate(mediana_log2~y,dots,median)
a <- ggplot(dots,aes(mediana_log2,y))+
  geom_vline(xintercept=0,linetype=2,colour="grey45")+
  geom_point(aes(colour=direction,shape=pass),size=1.34,stroke=.42,
    position=position_jitter(width=0,height=.29,seed=437))+
  geom_segment(data=med,aes(xend=mediana_log2,y=y-.34,yend=y+.34),linewidth=.77)+
  scale_shape_manual(values=c(1,16),labels=c("Holm P ≥ 0.05","Holm P < 0.05"))+
  scale_colour_manual(values=dircols,guide="none")+
  scale_y_continuous(breaks=1:5,labels=c("Methane/C1","Phosphorus","Sulfur","Nitrogen","Carbon"))+
  scale_x_continuous(breaks=-3:2,labels=c("1/8","1/4","1/2","1","2","4"))+
  labs(title="A   Depth contrasts in 437 KOs",x="Median 40 / 5 cm ratio",y=NULL)
up <- tapply(hab$up,hab$measure,sum)
n <- as.vector(rbind(test$aumentan[match(c("K00284","K00937","K11180"),test$KO)],
                     up[c("ammoniacal_N","phosphate","sulfide")]))
stopifnot(all(n==c(0,13,0,14,0,12)))
bars <- data.frame(y=6:1,v=c(n-17,n),direction=rep(names(dircols),each=6))
b <- ggplot(subset(bars,v!=0),aes(v,y,fill=direction))+
  geom_hline(yintercept=c(2.5,4.5),colour="grey75",linewidth=.35)+
  geom_col(orientation="y",width=.72)+geom_text(aes(x=v/2,label=abs(v)),size=3,colour="white")+
  scale_fill_manual(values=dircols,breaks=names(dircols))+scale_y_continuous(breaks=1:6,
    labels=rev(c("Fd-GOGAT","Ammoniacal N","Ppk","Phosphate","DsrA","Sulfide")))+
  scale_x_continuous(breaks=c(-17,-10,0,10,17),labels=abs,limits=c(-17,17))+
  labs(title="B   Genes and dissolved pools",x="Profiles with lower or higher values at 40 cm",y=NULL)
obs <- read("07_observaciones.csv")
means <- read("06_detalle.csv")
tests <- subset(read("12_familias.csv"),analisis=="cambio_40_5")
trend <- function(k,letter) {
  d <- subset(obs,panel==k)
  m <- subset(means,panel==k)
  stopifnot(nrow(d)==51,all(table(d$perfil)==3),nrow(m)==9)
  ggplot(d,aes(cm,media_geometrica,group=perfil,colour=sitio))+
    geom_line(alpha=.31,linewidth=.4)+
    geom_line(data=m,aes(cm,nivel,colour=localidad),inherit.aes=FALSE,linewidth=1.1)+
    geom_point(data=m,aes(cm,nivel,shape=localidad,colour=localidad),inherit.aes=FALSE,size=2.9)+
    scale_x_continuous(breaks=c(5,20,40))+expand_limits(y=0)+
    scale_colour_manual(values=site,guide=guide_legend(override.aes=list(shape=c(16,15,17))))+scale_shape_manual(values=c(16,15,17),guide="none")+
    labs(title=sprintf("%s   %s     Holm P = %.4f",letter,k,tests$p_Holm_34[tests$panel==k]),
         x="Depth (cm)",y="Relative representation")
}
saveplot(((a|b)/wrap_plots(trend("Sqr","C"),trend("AprAB","D"),nrow=1,guides="collect")) &
          theme(legend.position="bottom"),3,8.65,6.45)
# 4. The common rescaling in 02 cancels from ratios of absolute salinity differences.
env <- read("02_ambiente_z.csv")
ref <- reshape(subset(env,estadio %in% c("D","A","C"),select=c(sitio,cm,estadio,salinidad)),
               idvar=c("sitio","cm"),timevar="estadio",direction="wide")
ref$g_Salinity <- with(ref,100*(1-abs(salinidad.A-salinidad.C)/abs(salinidad.D-salinidad.C)))
end <- merge(read("15_avanzado.csv"),ref,by=c("sitio","cm"))
alt <- subset(read("24_contrastes_adicionales.csv"),estadio=="A")
cnt <- read("11_por_estrato.csv")
key <- function(d) paste(d$sitio,d$cm)
stopifnot(nrow(end)==9,nrow(alt)==18,all(table(key(alt))==2),setequal(key(end),key(alt)),
          all(end$g_Salinity>0),sum(end$g_Ambiente>0)==8,
          sum(rowSums(end[c("g_Kaiju","g_MAG","g_KO","g_Pfam")]>0)==4)==2,
          nrow(cnt)==9,setequal(key(cnt),key(end)),all(cnt$acerca+cnt$variable+cnt$aleja==17))
keys <- c("Salinity","Ambiente","Kaiju","MAG","KO","Pfam")
distance <- do.call(rbind,lapply(keys,function(k){
  col <- paste0("g_",k)
  stable <- if(k=="Salinity") rep(TRUE,9) else as.logical(end[[paste0("signo_estable_",k)]])
  if(k %in% keys[3:6]) for(i in 1:9)
    stable[i] <- stable[i] && all(sign(alt[[col]][key(alt)==key(end)[i]])==sign(end[[col]][i]))
  data.frame(site=end$sitio,depth=end$cm,measure=k,pct=end[[col]],stable=stable)
}))
distance$measure <- factor(distance$measure,keys,c("Salinity","Chemistry","Kaiju","MAGs","KO","Pfam"))
distance$y <- 4*(3-match(distance$site,sites))+4-match(distance$depth,c(5,20,40))
distance$direction <- ifelse(distance$pct>0,"Closer","Farther")
distance$label <- with(distance,sprintf("%+.1f%s",pct,ifelse(stable,"","*")))
stopifnot(all(abs(distance$pct)<=100),!anyNA(distance),sum(!distance$stable)==11)
distance$stable[distance$measure=="Salinity"] <- NA # Single definition, not a sensitivity comparison.
write.csv(distance,file.path(out,"Figure_4A_source.csv"),row.names=FALSE)
p <- ggplot(distance,aes(pct,y,colour=direction))+
  facet_grid(.~measure)+geom_vline(xintercept=0,colour="grey55",linewidth=.35)+
  geom_segment(aes(x=0,xend=pct,yend=y),linewidth=.75)+geom_point(size=1.85)+
  geom_text(aes(x=ifelse(pct>0,-8,8),hjust=ifelse(pct>0,1,0),label=label),size=2.8)+
  scale_colour_manual(values=gain,guide="none")+
  scale_x_continuous(limits=c(-104,104),breaks=c(-80,0,80))+
  scale_y_continuous(breaks=c(11:9,7:5,3:1),labels=paste(rep(sites,each=3),rep(c(5,20,40),3),"cm"))+
  labs(title="A   Distance to the local conserved sediment",
       subtitle="Advanced relative to Degraded     /     Negative = farther     •     Positive = closer     •     * Direction varies across analyses",
       x="Reduction in distance (%)",y=NULL)+theme(panel.grid.major.x=element_blank())
counts <- do.call(rbind,lapply(1:3,function(i)data.frame(site=factor(cnt$sitio,sites),depth=cnt$cm,
    sets=cnt[[c("acerca","variable","aleja")[i]]],dir=factor(names(gain)[i],names(gain)))))
q <- ggplot(counts,aes(sets,factor(depth,levels=c(40,20,5)),fill=dir))+
  geom_col(position=position_stack(reverse=TRUE),width=.74)+
  geom_text(aes(label=ifelse(sets>0,sets,""),colour=dir),position=position_stack(vjust=.5,reverse=TRUE),size=3)+
  scale_fill_manual(values=gain)+scale_colour_manual(values=c("white",ink,"white"),guide="none")+
  scale_x_continuous(breaks=c(0,5,10,17),expand=expansion(mult=.035))+facet_grid(.~site)+
  labs(title="B   Functional marker sets",x="Number of sets (out of 17)",y="Depth (cm)")
saveplot(p/q+plot_layout(heights=c(2.3,1)),4,9.15,6.65)
# 5. One column per locality throughout. Contrast units are kept separate.
marks <- c(K06155="GntT",K06156="GntU",K00634="Ptb",K00929="Buk",K05846="OpuBD",
  K00624="CRAT",K17735="CdhA",K15230="AclA",K15231="AclB",K17218="Sqr",K19713="TsdA",
  K04561="NorB",K00404="CcoN")
mk <- read("B_markers.tsv")
vertical <- read("C_depth_means.tsv")
dist <- read("D_distances.tsv")
stopifnot(setequal(mk$id,names(marks)),all(mk$q_BH<=.05),nrow(vertical)==9,
          all(abs(dist$endpoint_pct-100*(1-dist$A/dist$D))<1e-5,na.rm=TRUE))
hab$site <- factor(hab$site,sites)
hd <- subset(hab,measure %in% c("salinity","redox","sulfide","ammoniacal_N"))
hd$y <- match(hd$measure,c("ammoniacal_N","sulfide","redox","salinity"))
hd$value <- with(hd,ifelse(y<=2,sprintf("%d of %d higher",as.integer(up),as.integer(up+down)),
                      sprintf("%.1f   /   %.1f   /   %.1f",median_5_or_plot,median_20,median_40)))
a5 <- ggplot(hd,aes(1,y))+geom_tile(aes(fill=y%%2==0),width=1,height=1)+
  scale_fill_manual(values=c("#F1F5F7","white"),guide="none")+
  geom_text(aes(label=value),size=3,colour=ink)+facet_grid(.~site)+
  scale_y_continuous(breaks=1:4,labels=c("Ammoniacal N","Sulfide","Redox (mV)","Salinity"))+
  scale_x_continuous(expand=c(0,0),breaks=NULL)+labs(x=NULL,y=NULL,title="A   Sediment conditions",
  subtitle="Salinity and redox: medians at 5, 20 and 40 cm     /     Solutes: profiles with higher concentrations at 40 than at 5 cm")
heat <- function(limit,cols) scale_fill_gradient2(low=cols[1],mid="#F8FAFA",high=cols[2],
   limits=c(-limit,limit),oob=scales::squish,guide="none")
blocks <- do.call(rbind,lapply(sites,function(s)data.frame(site=s,id=mk$id,v=mk[[paste0("dCLR2_",s)]])))
blocks$y <- factor(blocks$id,rev(names(marks)))
b5 <- ggplot(blocks,aes(1,y,fill=v))+geom_tile(colour="white")+
  geom_text(aes(label=sprintf("%+.2f",v),colour=abs(v)>1.02),size=2.93)+
  scale_colour_manual(values=c("FALSE"=ink,"TRUE"="white"),guide="none")+
  scale_x_continuous(expand=c(0,0),breaks=NULL)+
  scale_y_discrete(labels=function(x)paste(marks[x],x,sep="   "),expand=expansion(add=.5))+
  facet_grid(.~site)+heat(1.5,c("#A44328","#176381"))+
  labs(title="B   Representation relative to the three-locality mean",x=NULL,y=NULL,
       subtitle="Stage-balanced differences in log2 CLR     /     Rust = lower     •     Blue = higher")
tr <- do.call(rbind,lapply(c("K17218","K04561","K00404"),function(k){
  z <- vertical[[k]]
  base <- z[vertical$depth_cm==5]
  names(base) <- vertical$locality[vertical$depth_cm==5]
  data.frame(site=vertical$locality,cm=vertical$depth_cm,delta=z-base[vertical$locality],gene=marks[[k]])
}))
tr$gene <- factor(tr$gene,c("Sqr","NorB","CcoN"))
c5 <- ggplot(tr,aes(delta,cm,group=gene,colour=gene,shape=gene))+
  geom_vline(xintercept=0,linetype=2,colour="grey55",linewidth=.35)+geom_line(linewidth=.66,orientation="y")+
  geom_point(size=2.2)+scale_y_reverse(breaks=c(5,20,40),expand=expansion(mult=.1))+
  scale_x_continuous(limits=c(-1.65,1.65),breaks=-1:1)+facet_grid(.~site)+
  scale_colour_manual(values=c("#117664","#B14729","#5554A1"))+scale_shape_manual(values=c(16,15,17))+
  labs(title="C   Vertical profiles relative to 5 cm",x="Difference in log2 CLR",y="Depth (cm)")
sets <- c(all="All KOs",core="Abundant core",III="Local differences",panel437="Five cycles")
ds <- subset(dist,layer=="KO" & subset %in% names(sets))
stopifnot(nrow(ds)==36,all(ds$dimensions[ds$subset=="III"]==2061))
d5 <- ggplot(ds,aes(factor(depth_cm),factor(subset,rev(names(sets))),fill=endpoint_pct))+
  geom_tile(colour="white")+geom_text(aes(label=sprintf("%+.0f",endpoint_pct),colour=abs(endpoint_pct)>34),size=2.95)+
  scale_colour_manual(values=c("FALSE"=ink,"TRUE"="white"),guide="none")+
  scale_y_discrete(labels=sets,expand=expansion(add=.5))+scale_x_discrete(expand=expansion(add=.5))+
  facet_grid(.~locality)+heat(50,gain[c(3,1)])+
  labs(title="D   Reduction in distance to the conserved plot (%)",x="Depth (cm)",y=NULL,
       subtitle="Advanced relative to Degraded     /     Orange = farther     •     Green = closer")
saveplot(a5/b5/c5/d5+plot_layout(heights=c(4,12,6,4.1)),5,8.25,10.5)
# S11. The adjusted PCA correlations are already shown in Fig. 1C.
land <- subset(hab,measure %in% c("ndvi_p50","water_prop_mndwi"))
s1 <- ggplot(land,aes(median_5_or_plot,factor(site,rev(sites)),colour=site))+
  geom_segment(aes(x=0,xend=median_5_or_plot,yend=factor(site,rev(sites))),linewidth=.75)+geom_point(size=2.2)+
  geom_text(aes(label=sprintf("%.2f",median_5_or_plot)),hjust=-.34,size=3)+
  facet_wrap(~measure,labeller=as_labeller(c(ndvi_p50="NDVI",water_prop_mndwi="Surface water fraction")))+
  scale_x_continuous(limits=c(0,1))+scale_colour_manual(values=site,guide="none")+
  labs(title="A   Landscape context",x="Median across sequenced plots",y=NULL)
# Compare the two annotation layers within each feature set, complementing Fig. 5D.
pair <- subset(dist,depth_cm==40 & subset %in% c("all","core") & layer %in% c("KO","PFAM"))
pair$y <- factor(pair$locality,rev(sites))
pair$set <- factor(pair$subset,c("all","core"),c("All filtered features","Reference core"))
stopifnot(all(table(pair$set,pair$layer,pair$y)==1))
s2 <- ggplot(pair,aes(endpoint_pct,y,colour=locality))+
  geom_vline(xintercept=0,colour="grey60")+
  geom_point(aes(shape=layer,group=layer),position=position_dodge(width=.49),size=2.6)+
  facet_grid(.~set)+scale_colour_manual(values=site,guide="none")+
  scale_shape_manual(values=c(KO=16,PFAM=17),labels=c("KO","Pfam"))+
  scale_x_continuous(limits=c(-40,55),breaks=seq(-40,50,20))+
  labs(title="B   Resemblance to the conserved plot at 40 cm",x="Reduction in distance (%)",y=NULL)
rho <- Reduce(function(x,y)merge(x,y,by=c("capa","funcion")),
              lapply(c("09_asociaciones.csv","21_resumen_sensibilidad.csv","23_control_esfuerzo_y_ceros.csv"),read))
rho$low <- with(rho,pmin(rho_media,minimo,rho_media_total_mediano_conjunto,rho_media_sin_ceros_sin_pseudocuenta))
rho$high <- with(rho,pmax(rho_media,maximo,rho_media_total_mediano_conjunto,rho_media_sin_ceros_sin_pseudocuenta))
rho$label <- with(rho,paste(c(Ambiente="Chemistry",Kaiju="Kaiju",MAG="MAGs")[capa],funcion,sep=" / "))
stopifnot(nrow(rho)==6,nrow(pair)==12,!anyNA(rho$low),!anyNA(rho$high))
rho$label <- sub("PFAM","Pfam",rho$label)
s3 <- ggplot(rho,aes(rho_media,label))+
  geom_vline(xintercept=0,colour="grey66")+
  geom_segment(aes(x=low,xend=high,yend=label),linewidth=1.25,colour="#83A9B7")+
  geom_point(size=2.8,colour=ink)+
  geom_text(aes(x=1.24,label=sprintf("%+.3f",rho_media)),size=3.2)+
  geom_text(aes(x=1.69,label=sprintf("%.4f",p_Holm)),size=3.2)+
  geom_text(aes(x=2.16,label=paste0(positivas,"/9")),size=3.2)+
  annotate("text",x=c(1.24,1.69,2.16),y=6.85,label=c("Mean rho","Holm P","Positive"),fontface="bold",size=3.1)+
  scale_y_discrete(expand=expansion(add=c(.55,1.2)))+
  scale_x_continuous(limits=c(-1,2.39),breaks=seq(-1,1,.5),expand=expansion(add=.04))+
  labs(title="C   Concordance of distances to the local reference",x="Mean Spearman correlation",y=NULL)
saveplot((s1/s2/s3)+plot_layout(heights=c(.78,1,1.24)),"S11",8.3,8.6)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
write.csv(data.frame(file=basename(inputs),md5=unname(tools::md5sum(inputs))),file.path(out,"inputs.csv"),row.names=FALSE)


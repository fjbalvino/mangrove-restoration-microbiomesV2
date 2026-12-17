#!/usr/bin/env Rscript
# Rscript 41b_integrate.R <extracted Supplementary Data 1> <new directory>
# Existing community data only. No MAG annotation or host assignment.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE)
stopifnot(length(args)==2,dir.exists(args[1]),!file.exists(args[2]))
out <- args[2]
dir.create(out,recursive=TRUE)
read <- function(s) {
  f <- file.path(args[1],s)
  read.table(f,header=TRUE,sep=if(endsWith(s,"tsv")) "\t" else ",",check.names=FALSE,
             comment.char="",quote="\"",stringsAsFactors=FALSE)
}
emit <- function(d,n) write.table(d,file.path(out,paste0(n,".tsv")),sep="\t",row.names=FALSE,quote=FALSE)
sites <- c("Tuxpan","Cozumel","Carmen")
depth <- c(5,20,40)
e <- read("36/01_perfiles_ambiente.csv")
m <- read("source_data/environment_51_plot_depth_means.tsv")
m <- m[match(e$muestra,m$sample_id),]
stopifnot(nrow(e)==51,!anyDuplicated(e$muestra),all(table(e$perfil,e$cm)==1),
          all(m$depth_cm==e$cm),all(m$locality==e$sitio),all(m$site_id==e$perfil),
          all(substr(m$stage,1,1)==e$estadio),all(m$sample_id==e$muestra))
e$redox <- m$redox
e$salinity <- m$salinity
e$sulfide <- m$sulfide/median(m$sulfide)
e$phosphate <- m$phosphate/median(m$phosphate)
e$ammoniacal <- m$ammoniacal_N/median(m$ammoniacal_N)
e$stage <- match(e$estadio,c("D","E","I","A","C"))
e <- e[order(match(e$sitio,sites),e$cm,e$stage,e$perfil),]
e$col <- ave(e$stage,e$sitio,e$cm,FUN=seq_along)
x <- read("41b/data/13_Kaiju_especies_conteos_pares.tsv")
tx <- read("41b/data/taxonomy.tsv")
rownames(x) <- x$taxon_id
tx <- tx[match(x$taxon_id,tx$taxon_id),]
x <- as.matrix(x[,e$muestra])
stopifnot(nrow(x)==22220,all(rownames(x)==tx$taxon_id),all(x>=0))
pp <- sweep(x,2,colSums(x),"/")
ph <- tx$phylum_name
ph[is.na(ph)|ph==""] <- "Unassigned"
r <- rowsum(pp,ph)
top <- names(sort(rowMeans(r),decreasing=TRUE))[1:6]
bars <- rbind(r[top,],Other=1-colSums(r[top,]))
stopifnot(max(abs(colSums(bars)-1))<1e-10)
logx <- log2(sweep(x+1,2,colSums(x)+nrow(x),"/"))
strict <- read("35/06_apoyo_completo.csv")
ka <- subset(strict,catalogo=="Kaiju")
mag <- subset(strict,catalogo=="MAG")
ns <- table(unique(ka[,c("id","sitio")])$id)
shared <- names(ns)[ns>=2]
shared <- shared[order(tx$taxon_name[match(shared,tx$taxon_id)])]
sn <- tx$taxon_name[match(shared,tx$taxon_id)]
stopifnot(length(shared)==5,nrow(ka)==189,length(ns)==171,max(ns)==2,nrow(mag)==13,all(strict$q_BH>.05))
# Cross-check input against the published counts for each screened taxon and sample.
a <- subset(read("35/10_perfiles.csv.gz"),catalogo=="Kaiju")
stopifnot(all(x[cbind(match(a$id,rownames(x)),match(a$muestra,colnames(x)))]==a$conteo),
          all(colSums(x)[a$muestra]==a$total_catalogo))
getko <- function(v) {
  y <- read(paste0("source_data/",v,"_normalized.tsv"))
  rownames(y) <- y$KO
  as.matrix(y[,e$muestra])
}
elig <- subset(read("source_data/eligibility.tsv"),eligible==TRUE)$KO
ko <- getko("primary")[elig,]
stopifnot(length(elig)==437,all(ko>1e-7))
variants <- c("primary","fractional","reference56","supported_fractional","both_mates")
ks <- lapply(variants,function(v) {
  y <- getko(v)[elig,]
  log2(y[rowSums(!is.finite(y)|y<=1e-7)==0,,drop=FALSE])
})
stopifnot(all(sapply(ks,nrow)==c(rep(437L,4),426L)))
markers <- list(Sqr="K17218",NorB="K04561",AclAB=c("K15230","K15231"),
                PstSCAB=c("K02040","K02037","K02038","K02036"),Ptb="K00634",Buk="K00929")
lmks <- sapply(markers,function(ids) colMeans(log2(ko[ids,,drop=FALSE])))
old <- read("39/resultados/07_observaciones.csv")
for(k in c("Sqr","aclAB","PstSCAB")){
 o <- old[old$panel==k,]
 stopifnot(max(abs(log2(o$media_geometrica)-lmks[o$muestra,if(k=="aclAB")"AclAB" else k]))<1e-7)
}
blocks <- split(seq_len(nrow(e)),interaction(e$sitio,e$cm))
S <- G <- E <- U <- H <- list()
for (b in blocks){
 site <- e$sitio[b[1]]; cm <- e$cm[b[1]]; key <- paste(site,cm)
 i <- function(st) b[e$estadio[b]==st]
 stopifnot(length(i("D"))==1,length(i("A"))==1,length(i("C"))==1,length(i("E"))==1,
           length(i("I"))==if(site=="Tuxpan")1 else 2)
 gain <- function(y) abs(y[,i("D")]-y[,i("C")])-abs(y[,i("A")]-y[,i("C")])
 g <- gain(logx); h <- gain(log2(ko))
 if (!dir.exists(file.path(out,"by_stratum"))) dir.create(file.path(out,"by_stratum"))
 endpoint <- function(y,full,kind) {
   d <- y[,i("D")]-y[,i("C")]
   a <- y[,i("A")]-y[,i("C")]
   emit(data.frame(id=rownames(y),fixed_set=full,log2_D_over_C=d,log2_A_over_C=a,
      log2_A_over_D=a-d,proximity_gain=abs(d)-abs(a)),
      paste0("by_stratum/",site,"_",cm,"_",kind))
 }
 endpoint(logx,rowSums(x<100)==0,"species")
 endpoint(log2(ko),rep(TRUE,nrow(ko)),"KO")
 good <- rowSums(x[,b]<100)==0
 hit <- ka[ka$sitio==site&ka$cm==cm,]
 stopifnot(all(good[hit$id]),max(abs(g[hit$id]-hit$distancia_ganada))<1e-6)
 summaryrow <- function(g,what) data.frame(site,cm,what,n=length(g),closer=sum(g>1e-12),
     farther=sum(g< -1e-12),ties=sum(abs(g)<=1e-12),pct=100*mean(g>1e-12))
 S[[key]] <- rbind(summaryrow(g[rowSums(x<100)==0],"Fixed species"),summaryrow(g,"All species"),summaryrow(g[good],"Supported species"),
                    summaryrow(g[hit$id],"Screened species"),summaryrow(h,"437 KOs"))
 U[[key]] <- do.call(rbind,c(lapply(seq_along(ks),function(j) summaryrow(gain(ks[[j]]),variants[j])),
   lapply(c(0.5,2),function(offset) summaryrow(gain(log2(sweep(x+offset,2,colSums(x)+offset*nrow(x),"/")))[rowSums(x<100)==0],paste("Offset",offset)))))
 G[[key]] <- data.frame(site,cm,id=shared,species=sn,gain=g[shared],screen=shared%in%hit$id,support=good[shared])
 E[[key]] <- data.frame(e[b,c("muestra","perfil","sitio","cm","estadio","col","redox","salinity","pH","sulfide","phosphate","ammoniacal")],
    sweep(lmks[b,],2,lmks[i("C"),],"-"),t(bars[,b]),check.names=FALSE)
 H[[key]] <- data.frame(sample=e$muestra[b],site,cm,plot=e$perfil[b],stage=e$estadio[b],
             t(sweep(logx[shared,b],1,logx[shared,i("C")],"-")),check.names=FALSE)
}
bind <- function(y) do.call(rbind,unname(y))
S <- bind(S);G <- bind(G);E <- bind(E);H <- bind(H);U <- bind(U)
emit(S,"endpoint_summary");emit(G,"recurrent_species");emit(E,"profile_values")
emit(H,"species_ratios");emit(U,"robustness")
emit(data.frame(id=names(ns),species=tx$taxon_name[match(names(ns),tx$taxon_id)],sites=as.integer(ns)),"screen_recurrence")
emit(strict[,c("catalogo","sitio","cm","id","nombre","direccion","balance","log2_D","log2_E","log2_I","log2_A","cambio_log2","distancia_ganada","q_BH")],"candidate_contrasts")
stopifnot(all(G$support),sum(rowSums(x<100)==0)==5839L)
# Exploratory change-on-change tests across paired plots. Within-site ranks,
# equal site weights. The six markers were chosen after inspecting profiles.
env <- c("redox","salinity","pH","sulfide","phosphate","ammoniacal")
vars <- c(names(markers),env)
at <- function(cm0) {
  ix <- which(e$cm==cm0)
  X <- cbind(lmks[ix,],as.matrix(e[ix,env]))
  rownames(X) <- e$perfil[ix]
  X[sort(rownames(X)),]
}
delta <- at(40)-at(5)
siteID <- e$sitio[match(rownames(delta),e$perfil)]
emit(data.frame(plot=rownames(delta),site=siteID,delta),"paired_differences")
set.seed(41613)
B <- 99999L
test <- expand.grid(marker=names(markers),variable=env,stringsAsFactors=FALSE)
null <- matrix(0,B,36)
for(site in sites) {
  X <- delta[siteID==site,]
  Z <- scale(apply(X,2,rank))/sqrt(nrow(X)-1)
  stopifnot(all(is.finite(Z)))
  test[[site]] <- as.vector(crossprod(Z[,names(markers)],Z[,env]))
  perm <- replicate(B,sample.int(nrow(Z)))
  for(j in seq_along(env)){
    re <- matrix(Z[,env[j]][perm],nrow(Z),B)
    jj <- 6*(j-1)+seq_len(6)
    null[,jj] <- null[,jj]+crossprod(re,Z[,names(markers)])/3
  }
}
test$rho <- rowMeans(test[,sites])
test$p <- (1+colSums(sweep(abs(null),2,abs(test$rho),"-")>= -1e-12))/(B+1)
test$q <- p.adjust(test$p,"BH")
emit(test[order(test$p),],"marker_environment")

# Publication layout in millimetres. Each rectangle and point is data driven.
ink <- "#163449"; muted <- "#486073"; pale <- "#EAF1F4"; paper <- "#FFFFFF"
phcol <- c("#296287","#23958C","#DA9740","#9973A8","#88B8D5","#C46457","#DBE1E3")
stagecol <- c(D="#C5483D",E="#BC8124",I="#89733D",A="#108478",C="#364C89")
pal <- function(z,limit,cols) colorRampPalette(cols)(401)[201+round(200*pmax(-1,pmin(1,z/limit)))]
gaincol <- function(z) pal(z,3,c("#B5512B","#F4F6F5","#00756F"))
relcol <- function(z) pal(z,1.5,c("#53549A","#F4F5F6","#AB3265"))
elements <- list()
add <- function(type,...) elements[[length(elements)+1]] <<- list(type,data.frame(...,stringsAsFactors=FALSE,row.names=NULL))
txlab <- function(x,y,s,sz=2.7,face="plain",co=ink,h=.5) add("text",x=x,y=y,s=s,sz=sz,face=face,co=co,h=h)
rec <- function(x,y,w,h,c) add("rect",x=x-w/2,y=y-h/2,u=x+w/2,v=y+h/2,co=c)
seg <- function(x,y,u,v,co="#BED0D8",w=.22) add("seg",x=x,y=y,u=u,v=v,co=co,w=w)
pt <- function(x,y,co,sz=1.5,shape=16) add("pt",x=x,y=y,co=co,sz=sz,shape=shape)
plotall <- function(width,height,id){
 p <- ggplot()+coord_cartesian(xlim=c(0,width),ylim=c(height,0),expand=FALSE)+
   scale_y_reverse()+scale_colour_identity()+scale_fill_identity()+scale_shape_identity()+
   scale_linewidth_identity()+scale_size_identity()+theme_void(base_family="DejaVu Sans")+
   theme(plot.background=element_rect(fill="white",colour=NA),plot.margin=margin(0,0,0,0))
 for(ty in c("rect","seg","pt","text")){
  dat <- do.call(rbind,lapply(elements,function(z) if(z[[1]]==ty)z[[2]]))
  if(is.null(dat))next
  p <- p+switch(ty,rect=geom_rect(data=dat,aes(xmin=x,xmax=u,ymin=y,ymax=v,fill=co)),
    seg=geom_segment(data=dat,aes(x=x,y=y,xend=u,yend=v,colour=co,linewidth=w)),
    pt=geom_point(data=dat,aes(x=x,y=y,colour=co,size=sz,shape=shape)),
    text=geom_text(data=dat,aes(x=x,y=y,label=s,size=sz,fontface=face,colour=co,hjust=h),
       family="DejaVu Sans",lineheight=.95))
 }
 for(ext in c("png","pdf","svg"))ggsave(file.path(out,paste0("Figure_",id,".",ext)),p,
  device=switch(ext,png=ragg::agg_png,pdf=grDevices::cairo_pdf,svg=svglite::svglite),
  width=width,height=height,units="mm",dpi=450,bg="white")
}
strip <- function(x,y,fun,limit){
 z <- seq(-limit,limit,length.out=100)
 rec(x+seq(0,29,length.out=100),y,.32,2.7,fun(z))
 txlab(x+c(0,14.5,29),y+4,c(paste0("−",limit),"0",paste0("+",limit)),2.25)
}
txlab(c(2,89),4,c("A   Taxonomic reassembly","B   Metabolic potential and sediment chemistry"),3.55,"bold",ink,0)
seg(2,8,86,8,ink,.36);seg(89,8,195,8,ink,.36)
txlab(c(5,25,56,79,96,125,171),13,c("cm","Phyla","Recurrent species","Species","KOs","Marker genes","Measured profiles"),2.75,"bold")
txlab(c(25,56,87.5,125,171),18,c("Kaiju pairs (%)","Proximity gain","% closer to reference","log₂ relative to C","By depth"),2.4,"plain",muted)
sitenames <- c("Tuxpan","Cozumel","Ciudad del Carmen")
rxn <- list(c("Sqr    Sulfide oxidation","NorB    Nitric oxide → N₂O"),c("AclAB    Citrate → acetyl-CoA + oxaloacetate","PstSCAB    Phosphate uptake"),c("Ptb    Butyryl-CoA → butyryl phosphate","Buk    Butyryl phosphate → butyrate"))
ax <- list(c("redox","sulfide"),c("salinity","pH"),c("redox","phosphate"))
axlab <- list(c("Eh (mV)","Sulfide (×)"),c("Salinity","pH"),c("Eh (mV)","Phosphate (×)"))
limits <- list(redox=c(-120,30),sulfide=c(0,3),salinity=c(20,90),pH=c(6,7.2),phosphate=c(0,3))
for(j in 1:3){
 loc <- sites[j]; y <- 24+(j-1)*48
 rec(98.5,y,193,6,pale);txlab(4,y,sitenames[j],3,"bold",ink,0)
 k <- names(markers)[(2*j-1):(2*j)]
 for(b in 1:2) txlab(c(94,152)[b],y,rxn[[j]][b],2.53,"bold")
 z <- E[E$sitio==loc,]; n <- max(z$col);z <- z[order(z$cm,z$col),]
 bx <- seq(11,37,length.out=n);bx[n] <- bx[n]+.6
 txlab(bx,y+6,z$estadio[1:n],2.55,"bold")
 hx <- 44+(0:4)*6.05
 txlab(hx,y+6,1:5,2.55,"bold")
 txlab(c(79,96),y+6,c("Taxa","KO"),2.45,"bold")
 yy <- y+c(15,26,37)
 txlab(5,yy,depth,2.75,"bold")
 for(u in 1:3){
  d <- z[z$cm==depth[u],]
  for(i in 1:n){
   a <- as.numeric(d[i,c(top,"Other")]); cs <- cumsum(a)
   rec(bx[i],yy[u]+4.55-9.1*(cs-a/2),if(n==6)4.45 else 5.3,9.1*a,phcol)
  }
  g <- G[G$site==loc&G$cm==depth[u],]
  stopifnot(all(g$id==shared))
  rec(hx,yy[u],5.8,9.1,gaincol(g$gain))
  txlab(hx,yy[u],sprintf("%.1f",round(g$gain,1)+0),2.14,"plain",ifelse(abs(g$gain)>1.88,"white",ink))
  for(i in which(g$screen)) {
    a <- hx[i];v <- yy[u];xs <- a+c(-2.84,2.84,2.84,-2.84,-2.84);ys <- v+c(-4.46,-4.46,4.46,4.46,-4.46)
    seg(xs[-5],ys[-5],xs[-1],ys[-1],ink,.38)
  }
  for(b in 1:2){
   value <- S$pct[S$site==loc&S$cm==depth[u]&S$what==c("Fixed species","437 KOs")[b]]
   a <- c(79,96)[b]
   txlab(a,yy[u]-1.15,sprintf("%.1f",value),3,"bold")
   rec(a,yy[u]+2.2,12,1.35,"#DFE7EC")
   rec(a-6+.06*value,yy[u]+2.2,.12*value,1.35,c("#327894","#167C71")[b])
   seg(a,yy[u]+1.15,a,yy[u]+3.25,ink,.2)
  }
 }
 seg(87.5,y+4,87.5,y+42,"#BDCBD2",.22)
 for(b in 1:2) {
  a <- c(115,137)[b]; lab <- k[b]; txlab(a,y+4.6,lab,2.45,"bold")
  xx <- a+seq(-8.1,8.1,length.out=n-1)
  txlab(xx,y+8.4,z$estadio[1:(n-1)],2.15)
  for(u in 1:3){
    v <- z[z$cm==depth[u]&z$estadio!="C",lab]
    rec(xx,yy[u],16.2/(n-2)-.24,9.1,relcol(v))
  }
  v <- ax[[j]][b]; lim <- limits[[v]]; a <- c(159.5,183)[b]
  txlab(a,y+5,axlab[[j]][b],2.45,"bold")
  txlab(a+c(-9,9),y+9,lim,2.1,"plain",muted)
  xp <- a-9+18*(z[[v]]-lim[1])/diff(lim)
  stopifnot(all(abs(xp-a)<=9))
  for(u in yy)seg(a-9,u,a+9,u,"#D5DFE4",.2)
  for(i in 1:n) {
   idx <- which(z$col==i); st <- z$estadio[idx[1]]
   if(st %in% c("D","A","C")){
    seg(xp[idx[-3]],yy[-3],xp[idx[-1]],yy[-1],stagecol[st],.32)
    pt(xp[idx],yy,stagecol[st],1.65,c(D=16,A=17,C=15)[st])
   } else pt(xp[idx],yy,"#9AABB2",1.05,16)
  }
 }
}
seg(2,165,195,165,ink,.27)
for(i in 1:7){
 a <- if(i<=4)4 else 51; b <- 171+((i-1)%%4)*4.6
 rec(a,b,3.1,2.9,phcol[i]);txlab(a+3,b,c(top,"Other")[i],2.45,"plain",ink,0)
}
txlab(49,185,"Bottom to top",2.3,"plain",muted,0)
txlab(3,191,"Species in two locality screens",2.6,"bold",ink,0)
txlab(3,196+4.45*(0:4),1:5,2.42,"bold",ink,0)
txlab(7,196+4.45*(0:4),sn,2.5,"italic",ink,0)
txlab(80,171,"Species proximity gain",2.6,"bold",ink,0)
strip(82,176,gaincol,3)
txlab(c(80,114),185,c("Farther","Closer"),2.3,"plain",muted,c(0,1))
txlab(129,171,"Gene representation relative to C",2.6,"bold",ink,0)
strip(134,176,relcol,1.5)
txlab(c(131,166),185,c("Lower","Higher"),2.3,"plain",muted,c(0,1))
txlab(80,191,"Restoration stage",2.6,"bold",ink,0)
pt(c(81,111,145),196,stagecol[c("D","A","C")],1.8,c(16,17,15))
txlab(c(84,114,148),196,c("D  Degraded","A  Advanced","C  Conserved"),2.5,"plain",ink,0)
pt(81,201,"#9AABB2",1.2)
txlab(84,201,"E  Early     I  Intermediate     Each column represents one plot.",2.42,"plain",ink,0)
txlab(80,208,"Outlines mark species meeting the local descriptive screen.",2.43,"plain",muted,0)
txlab(80,213,"×  Relative to the median across the 51 sediment samples.",2.43,"plain",muted,0)
plotall(197,218,"6")

# Selected taxonomic profiles. All rows passing the stated cross-site rule
# and all genome candidates from the complete-support screen.
elements <- list()
qa <- ka[ka$id%in%shared,]
stopifnot(nrow(qa)==12)
for(i in seq_len(nrow(qa))){
 d <- qa[i,];t <- subset(H,site==d$sitio & cm==d$cm)
 v <- tapply(t[[as.character(d$id)]],t$stage,mean)
 stopifnot(max(abs(v[c("D","E","I","A")]-as.numeric(d[c("log2_D","log2_E","log2_I","log2_A")])))<1e-6)
}
profile_rows <- function(d,y,title,isMAG){
 txlab(3,y,title,3.5,"bold",ink,0)
 rec(98,y+7,191,5.7,pale)
 txlab(c(4,26,36),y+7,c("Site","cm",if(isMAG)"Genome ID" else "Kaiju species"),2.57,"bold",ink,c(0,.5,0))
 if(isMAG)txlab(91,y+7,"Lineage",2.55,"bold",ink,0)
 xx <- c(127,138,149,160)
 txlab(c(xx,173,186),y+7,c("D","E","I","A","Gain","q"),2.55,"bold")
 d <- d[order(match(d$sitio,sites),d$cm,d$nombre,d$id),]
 for(i in seq_len(nrow(d))){
  a <- d[i,];yy <- y+10+6.5*(i-.5)
  if(i%%2==0)rec(98,yy,191,6.4,"#F2F6F7")
  txlab(4,yy,a$sitio,2.55,"plain",ink,0);txlab(26,yy,a$cm,2.55)
  if(isMAG){
   txlab(36,yy,a$id,2.32,"plain",ink,0);txlab(91,yy,a$nombre,2.21,"plain",ink,0)
  }else txlab(36,yy,a$nombre,2.75,"italic",ink,0)
  v <- as.numeric(a[c("log2_D","log2_E","log2_I","log2_A")])
  rec(xx,yy,10.8,6.1,pal(v,4,c("#53549A","#F4F5F6","#AB3265")))
  txlab(xx,yy,sprintf("%+.2f",v),2.43,"plain",ifelse(abs(v)>2.6,"white",ink))
  txlab(173,yy,sprintf("%+.2f",a$distancia_ganada),2.5,"bold",if(a$distancia_ganada>0)"#00685F" else "#A14625")
  txlab(186,yy,sprintf("%.3f",a$q_BH),2.42)
 }
}
profile_rows(qa,5,"A   Species meeting the descriptive screen in two localities",FALSE)
profile_rows(mag,101,"B   Genome recruitment across restoration stages",TRUE)
seg(3,198,194,198,ink,.3)
txlab(3,203,"Log₂ proportion relative to the local conserved horizon",2.75,"bold",ink,0)
strip(5,209,function(x)pal(x,4,c("#53549A","#F4F5F6","#AB3265")),4)
txlab(45,209,"D   Degraded       E   Early       I   Intermediate       A   Advanced",2.62,"plain",ink,0)
txlab(45,214,"Positive gain indicates greater resemblance in Advanced. No trend met q < 0.05.",2.54,"plain",muted,0)
plotall(197,219,"S13")


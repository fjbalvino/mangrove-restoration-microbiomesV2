# Se ejecuta desde 620_fisicoquimica_jerarquica.R con sus objetos en el entorno.
# Todas las figuras son calculadas a partir de datos observados, sin imagen generativa.
theme_set(theme_bw(base_size=11) + theme(panel.grid.minor=element_blank(),
  panel.grid.major=element_line(color="#ECECEC",linewidth=.3), strip.background=element_rect(fill="#F2F2F2"),
  strip.text=element_text(color="black"), legend.position="bottom", plot.title=element_text(face="bold"),
  legend.title=element_text(face="bold"), legend.box="vertical", legend.box.just="left", plot.caption=element_text(hjust=0,color="#444444",size=9)))
stage_short <- c("Degradado","Temprana","Intermedia","Avanzada","Conservado")
scales_aesthetic <- function() list(scale_fill_manual(values=colors,breaks=stages,labels=stage_short,drop=FALSE,name="Estadio"),
   scale_color_manual(values=colors,breaks=stages,labels=stage_short,drop=FALSE,name="Estadio"),
   scale_shape_manual(values=shapes,name="Localidad",drop=FALSE))
guide_style <- function() guides(color="none",
  fill=guide_legend(nrow=1,order=1,override.aes=list(shape=21,color="#252525",size=3,alpha=1)),
  shape=guide_legend(nrow=1,order=2,override.aes=list(fill="white",color="#252525",size=3,alpha=1)),
  size=guide_legend(nrow=1,order=3,override.aes=list(shape=21,fill="#777777",color="#252525",alpha=1)))
savefig <- function(p,name,w,h) {
  if (!is.null(p$labels$caption)) p$labels$caption <- paste(strwrap(p$labels$caption,width=floor(w*13)),collapse="\n")
  ggsave(file.path(run,"figuras",paste0(name,".png")),p,width=w,height=h,dpi=320,bg="white")
  ggsave(file.path(run,"figuras",paste0(name,".pdf")),p,width=w,height=h,device=grDevices::cairo_pdf,bg="white")
}
# Lineas finas: perfiles A/B/C; linea gruesa: media del sitio. Color siempre estadio.
for (block in list(list(v=vars[1:4],name="F1a_perfiles_fisicos",h=11),list(v=vars[5:9],name="F1b_perfiles_nutrientes",h=13))) {
  pp <- ggplot(long[variable %in% block$v],aes(depth_cm,value)) +
    geom_line(aes(group=profile_id,color=stage),alpha=.28,linewidth=.35) +
    geom_point(aes(fill=stage,shape=locality),size=1.5,color="#252525",stroke=.25,alpha=.7) +
    geom_line(data=sm[variable %in% block$v],aes(y=mean,group=site_id,color=stage),linewidth=.85) +
    facet_grid(variable~locality,scales="free_y",labeller=labeller(variable=label)) +
    scale_x_continuous(breaks=c(5,20,40)) + scales_aesthetic() +
    labs(x="Profundidad nominal (cm)",y=NULL,title="Estratificación ambiental de los 19 sitios",
      caption="Puntos y líneas finas: perfiles A/B/C. Líneas gruesas: medias por sitio. Las líneas conectan profundidades, no tiempo.") +
    guide_style()
  savefig(pp,block$name,11.4,block$h)
}
# 19 fichas completas; todas las variables en unidades registradas.
grDevices::cairo_pdf(file.path(run,"figuras","Fichas_19_sitios.pdf"),width=10,height=10.7,onefile=TRUE)
for (ss in site_order) {
  dl <- long[site_id == ss]; sl <- sm[site_id == ss]
  psite <- ggplot(dl,aes(depth_cm,value)) +
    geom_line(aes(group=profile_id,color=stage),alpha=.65,linewidth=.55) +
    geom_linerange(data=sl,aes(x=depth_cm,ymin=min,ymax=max),inherit.aes=FALSE,color="#888888",linewidth=.5) +
    geom_point(aes(fill=stage,shape=locality),size=2.4,color="#202020",stroke=.5) +
    geom_line(data=sl,aes(y=mean,group=site_id),color="black",linewidth=.75,linetype=2) +
    geom_text(aes(label=profile),nudge_x=1.3,size=2.5,check_overlap=TRUE) +
    facet_wrap(~variable,scales="free_y",ncol=3,labeller=labeller(variable=label)) +
    scale_x_continuous(breaks=c(5,20,40),limits=c(3,45)) + scales_aesthetic() +
    labs(title=paste(ss,as.character(dl$locality[1]),sep=" · "),subtitle=as.character(dl$stage[1]),
      x="Profundidad nominal (cm)",y=NULL,caption="A/B/C: perfiles. Línea negra discontinua: media.\nBarras: mínimo–máximo observado; no son intervalos de confianza.") +
    theme(legend.position="none",plot.margin=margin(12,15,12,10))
  print(psite)
}
dev.off()
# PCA descriptiva de 57 medias sitio x profundidad, 9 mediciones no duplicadas.
pc <- ggplot(scores,aes(PC1,PC2)) +
  geom_path(aes(group=site_id),color="#B7B7B7",linewidth=.4) +
  geom_point(aes(fill=stage,shape=locality,size=depth_cm),color="#242424",stroke=.65) +
  geom_text(data=scores[depth_cm==40],aes(label=site_id),nudge_y=.13,size=2.7,check_overlap=TRUE) +
  scales_aesthetic() + scale_size_continuous(range=c(2.5,4.8),breaks=c(5,20,40),name="Profundidad (cm)") +
  labs(title="Ambientes sedimentarios",x=sprintf("PC1 (%.1f%%)",100*pvar[1]),y=sprintf("PC2 (%.1f%%)",100*pvar[2]),
    caption="Cada punto resume tres perfiles. Se conectan profundidades del mismo sitio; etiquetas a 40 cm. Sin elipses inferenciales.") +
  guide_style()
savefig(pc,"F2a_PCA_57_medias",10.4,7.1)
loads <- data.table(variable=vars,PC1=pca$rotation[,1],PC2=pca$rotation[,2])
loads <- melt(loads,id.vars="variable",variable.name="axis",value.name="loading")
loads[,variable:=factor(variable,levels=rev(vars),labels=rev(labels))]
pl <- ggplot(loads,aes(loading,variable)) + geom_vline(xintercept=0,color="#AAAAAA") +
  geom_segment(aes(xend=0,yend=variable),color="#555555",linewidth=.8) + geom_point(size=2.5,color="#222222") +
  facet_wrap(~axis,nrow=1) + labs(x="Carga del componente",y=NULL,title="Variables que definen los dos primeros ejes")
savefig(pl,"F2b_PCA_cargas",9.6,5)
z <- as.data.table(scale(pm)); z[,sample:=paste(means$site_id,means$depth_cm,sep=" · ")]
hz <- melt(z,id.vars="sample",variable.name="variable",value.name="z")
sample_levels <- rev(z$sample)
hz[,sample:=factor(sample,levels=sample_levels)]
hz[,variable:=factor(variable,levels=vars,labels=c("Temp.","Salinidad","pH","Redox","NO2–N","NO3–N","N amon.","PO4","Sulfuro"))]
ph <- ggplot(hz,aes(variable,sample,fill=z)) + geom_tile(color="white",linewidth=.15) +
  scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=0,name="z") +
  labs(x=NULL,y="Sitio · profundidad (cm)",title="Mapa ambiental de los 19 sitios",caption="Color: desviación estandarizada de cada variable, no estadio. Nutrientes transformados con asinh; escala definida en tabla 10.") +
  theme(panel.grid=element_blank(),axis.text.y=element_text(size=6.6),axis.text.x=element_text(angle=35,hjust=1),legend.position="right")
savefig(ph,"F2c_mapa_calor_57",7.7,12.5)
# Referencias locales del conjunto metagenomico: ninguna mezcla con CC7 o TX2.
refmain <- rd[reference_matched_51==TRUE & variable %in% c("salinity","redox")]
pr <- ggplot(refmain,aes(site_id,difference)) +
  geom_hline(yintercept=0,color="#656565",linetype=2) +
  geom_point(aes(fill=stage,shape=locality,size=depth_cm),color="#222222",stroke=.6,position=position_dodge(width=.4)) +
  facet_wrap(variable~locality,scales="free",ncol=3,labeller=labeller(variable=label)) +
  scales_aesthetic() + scale_size_continuous(range=c(2.2,4.3),breaks=c(5,20,40),name="Profundidad (cm)") +
  labs(x=NULL,y="Media del sitio menos media del referente",title="Diferencias respecto de las referencias locales",
    caption="Referentes: CC5, CZ3 y TX1 a igual profundidad. Comparaciones descriptivas; signo positivo no equivale a mejor condición.") +
  guide_style() + theme(axis.text.x=element_text(angle=45,hjust=1))
savefig(pr,"F3_referencias_salinidad_redox",11.5,7.9)
pp <- ggplot(delta[variable %in% c("salinity","redox")],aes(site_id,delta40_5)) +
  geom_hline(yintercept=0,color="#888888",linetype=2) +
  geom_point(aes(fill=stage,shape=locality),size=2.4,color="#222222",stroke=.5,position=position_jitter(width=.13,height=0,seed=seed)) +
  facet_wrap(variable~locality,scales="free",ncol=3,labeller=labeller(variable=label)) + scales_aesthetic() +
  labs(x=NULL,y="Cambio pareado entre 40 y 5 cm",title="La estratificación de salinidad y redox no coincide",
    caption="Cada punto es la diferencia del mismo perfil. N = 57 perfiles anidados en 19 sitios; los perfiles de un sitio comparten la unidad de inferencia.") +
  guide_style() + theme(axis.text.x=element_text(angle=45,hjust=1))
savefig(pp,"F4_cambios_verticales_pareados",11.5,7.5)
# Inundacion es una medicion superficial por perfil, no una variable repetida por profundidad.
pw <- ggplot(surface,aes(factor(site_id,levels=site_order),inundation_cm)) +
  geom_point(aes(fill=factor(stage,levels=stages),shape=locality),size=2.5,stroke=.5,color="#222222",
    position=position_jitter(width=.15,height=0,seed=seed)) + facet_wrap(~locality,scales="free_x",nrow=1) +
  scales_aesthetic() + labs(x=NULL,y="Lámina de agua registrada (cm)",title="Inundación durante la visita de muestreo",
    caption="Tres perfiles por sitio. Esta medición no estima frecuencia ni duración de inundación.") +
  guide_style() + theme(axis.text.x=element_text(angle=45,hjust=1))
savefig(pw,"S1_inundacion",11,4.9)
res <- rbindlist(residuals_all)
grDevices::cairo_pdf(file.path(run,"figuras","Diagnosticos_9_modelos.pdf"),width=10,height=5.4,onefile=TRUE)
for (v in vars) {
  r <- res[variable==v]
  p1 <- ggplot(r,aes(fitted,residual)) + geom_hline(yintercept=0,color="#999999") +
    geom_point(aes(shape=locality),size=1.5,alpha=.65) + scale_shape_manual(values=shapes) +
    labs(x="Ajustado",y="Residuo / sigma",title=label[v]) + theme(legend.position="none")
  p2 <- ggplot(r,aes(sample=residual)) + stat_qq(size=1.3) + stat_qq_line(color="#777777") + labs(x="Cuantil normal",y="Cuantil observado")
  print(patchwork::wrap_plots(p1,p2,ncol=2))
}
dev.off()
log("Figuras generadas con colores y formas canónicos; fichas de los 19 sitios incluidas.")

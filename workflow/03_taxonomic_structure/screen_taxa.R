#!/usr/bin/env Rscript
# Distributional candidates for the optional TITAN2 analysis, from taxon counts.
args <- commandArgs(TRUE)
arg <- function(k) {i <- match(k,args); if(is.na(i)||i==length(args)) stop('Missing ',k); args[i+1L]}
if(!requireNamespace('diptest',quietly=TRUE)) stop('Install diptest first')
out <- arg('--out');dir.create(out,recursive=TRUE,showWarnings=FALSE)
counts <- as.matrix(read.delim(arg('--counts'),row.names=1,check.names=FALSE))
meta <- read.csv(arg('--metadata'),check.names=FALSE)
stopifnot(!anyDuplicated(meta$sample_id),setequal(colnames(counts),meta$sample_id),all(is.finite(counts)),all(counts>=0))
counts <- counts[,meta$sample_id,drop=FALSE]
keep <- rowSums(counts>0)>=5 & rowSums(counts)>=20
x <- log(t(counts[keep,,drop=FALSE])+1)
x <- sweep(x,1,rowMeans(x),'-');x <- x[,apply(x,2,sd)>=.05,drop=FALSE]
sarle <- function(z) {v<-z-mean(z);m2<-mean(v^2);(mean(v^3)^2/m2^3+1)/(mean(v^4)/m2^2)}
bc <- apply(x,2,sarle)
dip <- apply(x,2,function(z) diptest::dip.test(z)$p.value)
table <- data.frame(taxon_id=colnames(x),Sarle_BC=bc,Dip_P=dip,Dip_Q_BH=p.adjust(dip,'BH'),row.names=NULL)
table$retained <- table$Sarle_BC>.555 & table$Dip_Q_BH<=.05
# Preserve the original candidate ordering; residual metrics do not select taxa.
residual <- qr.resid(qr(model.matrix(~locality+factor(depth_cm),meta)),x)
table$residual_Sarle_BC <- apply(residual,2,sarle)
table$residual_Dip_Q_BH <- p.adjust(apply(residual,2,function(z) diptest::dip.test(z)$p.value),'BH')
table <- table[order(table$residual_Dip_Q_BH,-table$residual_Sarle_BC),]
write.table(table,file.path(out,'distributional_screen.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(table[table$retained,'taxon_id',drop=FALSE],file.path(out,'candidate_taxa.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
png(file.path(out,'Taxonomic_distributional_screen.png'),width=3600,height=2400,res=600)
plot(table$Sarle_BC,-log10(pmax(table$Dip_Q_BH,.Machine$double.xmin)),pch=16,cex=.4,
 col=ifelse(table$retained,'#0072b2','#c4c9cd'),xlab='Sarle bimodality coefficient',ylab='−log10(BH-adjusted dip-test P)')
abline(v=.555,h=-log10(.05),lty=2,col='#555555');dev.off()
cat('Taxa screened:',nrow(table),'; retained:',sum(table$retained),'\n')

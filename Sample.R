#Suppose that GSE237419_gse_HCSDRS_WT_SleepIntegration_salmon.txt.gz was downloaded from https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113754
# and is placed at the current directory
x2 <- read.delim("GSE237419_gse_HCSDRS_WT_SleepIntegration_salmon.txt.gz")

#generating tensor
Z <- array(NA,c((dim(x2)[1]-1),3,5,5))
Z[,1,2:4,1] <- data.matrix(x2[-1,2:4]) #HC3
Z[,2,2:4,1] <- data.matrix(x2[-1,33:35]) #SD3
Z[,1,,2] <- data.matrix(x2[-1,5:9]) #HC5
Z[,2,,2] <- data.matrix(x2[-1,36:40]) #SD5
Z[,3,,2] <- data.matrix(x2[-1,25:29]) #RS2
Z[,1,,3] <- data.matrix(x2[-1,15:19]) #HC6
Z[,2,2:4,3] <- data.matrix(x2[-1,41:43]) #SD6
Z[,3,2:4,3] <- data.matrix(x2[-1,30:32]) #RS6
Z[,1,,4] <-  data.matrix(x2[-1,10:14]) #HC7
Z[,1,,5] <-  data.matrix(x2[-1,20:24]) #HC12

#Normalization and zero filling
Z <- apply(Z,2:4,scale)
Z[is.na(Z)] <- 0

#Tensor decomposition
HOSVD <- hosvd(as.tensor(Z),c(10,3,5,5))

#visualization of singular value vectors and core tensor
pdf(file="PC.pdf",width=15,height = 5)
par(mfrow=c(1,3))
plot(HOSVD$U[[2]][,1],lwd=2,type="h",ylim=c(-1,0),xlab="j",ylab="",main="U1",cex.main=2,cex=2,cex.lab=2,cex.axis=2);abline(0,0,col=2,lty=2,lwd=2)
plot(HOSVD$U[[2]][,2],lwd=2,type="h",xlab="j",ylab="",main="U2",cex.main=2,cex=2,cex.lab=2,cex.axis=2);abline(0,0,col=2,lty=2,lwd=2)
plot(HOSVD$U[[2]][,3],lwd=2,type="h",xlab="j",ylab="",main="U3",cex.main=2,cex=2,cex.lab=2,cex.axis=2);abline(0,0,col=2,lty=2,lwd=2)
par(mfrow=c(1,1))
dev.off()

pdf(file="PC2.pdf",width=10,height = 5)
par(mfrow=c(1,2))
plot(HOSVD$U[[3]][,1],lwd=2,type="h",ylim=c(-1,0),xlab="k",ylab="",main="U1",cex.main=2,cex=2,cex.lab=2,cex.axis=2);abline(0,0,col=2,lty=2,lwd=2)
plot(HOSVD$U[[4]][,1],lwd=2,type="h",ylim=c(-1,0),xlab="m",ylab="",main="U1",cex.main=2,cex=2,cex.lab=2,cex.axis=2);abline(0,0,col=2,lty=2,lwd=2)
par(mfrow=c(1,1))
dev.off()

pdf(file="G.pdf",width=10,height = 5)
par(mfrow=c(1,2))
barplot(HOSVD$Z@data[,2,1,1],lwd=2,type="h",main="G(l1,2,1,1)",cex.main=2,cex=2,cex.lab=2,cex.axis=2);abline(0,0,col=2,lty=2,lwd=2)
barplot(HOSVD$Z@data[,3,1,1],lwd=2,type="h",main="G(l1,3,1,1)",cex.main=2,cex=2,cex.lab=2,cex.axis=2);abline(0,0,col=2,lty=2,lwd=2)
par(mfrow=c(1,1))
dev.off()

#Optimization of standard deviation and gene selection
k0<-2
th <- function(sd){
  P2<- pchisq(((HOSVD$U[[1]][,k0]-mean(HOSVD$U[[1]][,k0]))/sd)^2,1,lower.tail=F)
  hc<- hist(1-P2,breaks=100,plot=F)
  return(sd(hc$count[1:sum(hc$mid<1-min(P2[p.adjust(P2,"BH")>0.01]))]))
}

pdf(file="optimize.pdf")
par(mfrow=c(2,2))
for (k0 in 2:3)
  {
  cat(k0," ")
sd <- optim(0.003,th)$par
P1<- pchisq(((HOSVD$U[[1]][,k0]-mean(HOSVD$U[[1]][,k0]))/sd)^2,1,lower.tail=F)
#hist(1-P1,breaks=100)
aa <- seq(0.5*sd,2*sd,by=0.05*sd)
bb<-apply(matrix(seq(0.5*sd,2*sd,by=0.05*sd),ncol=1),1,th)
plot(aa,bb,xlab="sigma_l",ylab="sigma_h",type="o",cex.lab=2,cex.axis=2)
arrows(sd,max(bb),sd,min(bb),col=2)
hist(1-P1,breaks=100,xlab="1-Pi",cex.lab=2,cex.axis=2)
}
par(mfrow=c(1,1))
dev.off()
table(p.adjust(P1,"BH")<0.01)
#k0<-2
#FALSE  TRUE 
#52125  2182 
#k0<-3
#FALSE  TRUE 
#51515  2792 

#gene selection
#k0<-2 or k0<-3
gene_map <- select(
  org.Mm.eg.db,
  keys = unlist(lapply(strsplit(x2[-1,1][p.adjust(P1,"BH")<0.01],".",fixed=T),"[",1)),
  columns = c("ENSEMBL","SYMBOL"),
  keytype = "ENSEMBL"
)


genes <- unlist(gene_map[,2])
genes <- genes[!is.na(genes)]


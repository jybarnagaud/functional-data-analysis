#########################################
## Traitement des données multivariées ##
######################################### Morgan Godard
rm(list=ls())
## Package
require(fda)
require(mclust)
require(classInt)
require(plotrix)
library(sf)
library(ggplot2)
library(maps)
library(patchwork)

## Changement du répertoire de travail

## Chargement des données et des coordonnées des routes
data=readRDS("data/avifaune.rds")
road=read.table("data/coords_807_rt.txt",header=TRUE)

## Définition des constantes
nbase=10 # nombre de bases max. Prendre volontairement plus de bases que l'optimal pour que la courbe soit plus influenc?e par le bruit
# de cette mani?re dans les approximations / l'acp, si on montre que le bruit n'a pas d'importance l'inf?rence est plus robuste
# = ne pas mettre le bruit de c?t? d?s le lissage des courbes. !! 15 est un peu trop, acp instable

Tps_int=seq(1970,2011,1)

## Tri des données en fonction de la route
dataR=by(data[,-1],data[,1],list) # chaque item de la liste est une matrice pour une route
dataR=lapply(dataR,function(x) apply(x,2,as.numeric))
names(dataR)=levels(data[,1])
code=names(dataR)

## Suppression des routes non échantillonnées entre 1970 et 2011 (aux marges: il faut tjs avoir le mm point de d?part et d'arriv?e)
na1970=sapply(dataR,function(x) x[1,1]) # on perd 300 routes
na1970=which(na1970!=1970)
dataR=dataR[-na1970]
code=code[-na1970]

na2011=sapply(dataR,function(x) x[nrow(x),1])
na2011=which(na2011!=2011)
dataR=dataR[-na2011]
code=code[-na2011]

## Extraction des trois variables d'interet: richesse, ?quit., abondance totale
variables=names(data)[c(3,4,5)]
for (i in 1:length(variables))
{
  assign(variables[i],lapply(dataR,function(x) x[,c(1,i+1)]))
}

# ## Création Matrice pour David (aucun NA supprimé)
# for (i in 1:length(richesse_spec))
# {
#   mat=richesse_spec[[i]]
#   mat=rbind(mat,cbind(Tps_int[which(is.na(match(Tps_int,mat[,1])))],rep(NA,length(Tps_int[which(is.na(match(Tps_int,mat[,1])))]))))
#   mat=mat[order(mat[,1]),]
#   richesse_spec[[i]]=mat
# }

# mat_richesse=Tps_int
# for (i in 1:length(richesse_spec))
# {
#   mat_richesse=cbind(mat_richesse,richesse_spec[[i]][,2])
# }
# mat_richesse=apply(mat_richesse,2,as.numeric)

# ## Suppression des NA pour approximation
# for (i in 1:length(variables))
# {
#   var=get(variables[i])
#   
#   for (k in 1:length(var))
#   {
#     navar=which(is.na(var[[k]][,2]))
#     if (length(navar)!=0) 
#       {
#       var[[k]]=var[[k]][-navar,]
#       }
#   }
#   assign(variables[i],var)
# }

## Rééchantillonnage pour boucher les NAs: pour certains points il y a bcp de trous -> instable si on augmente bcp le nb de bases. Pour
# ?a on interpole en r??chantillonnant les points qui manquent (on pourrait aussi faire une approximation p?nalis?e, ? mentionner dans le matmed)
for (i in 1:length(variables))
{
  var=get(variables[i])
  
  for (k in 1:length(var))
  {
    lvar=approxfun(var[[k]][,2]~var[[k]][,1])
    var[[k]]=cbind(Tps_int,lvar(Tps_int))
  }
  assign(variables[i],var)
}

## Normalisation des différentes variables (L'équitabilité est déjà comprise en 0 et 1)
for (i in 1:2)
{
  var=get(variables[i])
  for (k in 1:length(var))
  {
    var[[k]][,2]=var[[k]][,2]/max(var[[k]][,2])
  }
  assign(variables[i],var)
}

## Approximations (nbase est fortement bruit?e, cf explications au dessus)
myb=create.bspline.basis(rangeval=c(1970,2011),nbasis=nbase)
namefda=character()
for (i in 1:length(variables))
{
  namefda[i]=paste("fd.",variables[i],sep="")
  var=get(variables[i])
  appro=Data2fd(var[[1]][,1],var[[1]][,2],myb)
  for (k in 2:length(var))
  {
    A=Data2fd(var[[k]][,1],var[[k]][,2],myb)
    appro$coefs=cbind(appro$coefs,A$coefs)
  }
  assign(namefda[i],appro)
}
  
## On créer un objet fd contenant tous les fd. L'array fd.tot$coefs contient donc toutes les matrices coefs.
array.coefs=array(dim=c(dim(fd.richesse_spec$coefs)[1],dim(fd.richesse_spec$coefs)[2],length(namefda)))
for (i in 1:length(variables))
{
  var=get(namefda[i])
  array.coefs[,,i]=var$coefs
}
fd.tot=fd.richesse_spec
fd.tot$coefs=array.coefs

# Rééchantillonnage pour les diverses représentations (on r??chantillonne des valeurs pr?dites)
eval=eval.fd(Tps_int,fd.tot) # l'eval se fait tout seul pour les 3 variables (cet objet a toutes les courbes)
evalmean=eval.fd(Tps_int,mean.fd(fd.tot)) # courbe moyenne de chaque variable
evalsd=eval.fd(Tps_int,sd.fd(fd.tot)) # courbe sd de chaque variable

# plot de la courbe moyenne
par(mfcol=c(2,3))
plot(Tps_int,evalmean[,,1],type="l",xlab="",ylab="Mean normed curve",lwd=2,main="Species Richness",ylim=c(0,1))
mtext(at=1972,line=0.5,text="(a)",font=2)
plot(Tps_int,evalsd[,1],type="l",xlab="Years",ylab="Standard deviation of the normed curve",lwd=2)
mtext(at=1972,line=0.5,text="(d)",font=2)

plot(Tps_int,evalmean[,,2],type="l",xlab="",ylab="",lwd=2,main="Abundance",ylim=c(0,1))
mtext(at=1972,line=0.5,text="(b)",font=2)
plot(Tps_int,evalsd[,2],type="l",xlab="Years",ylab="",lwd=2)
mtext(at=1972,line=0.5,text="(e)",font=2)

plot(Tps_int,evalmean[,,3],type="l",xlab="",ylab="",lwd=2,main="Evenness",ylim=c(0,1))
mtext(at=1972,line=0.5,text="(c)",font=2)
plot(Tps_int,evalsd[,3],type="l",xlab="Years",ylab="",lwd=2)
mtext(at=1972,line=0.5,text="(f)",font=2)

## FPCA multivariée
source(file = "functions/FPCA.multi.R")
source(file="functions/plot.pca.multi.R")

# pcatot=pca.fd(fd.abondance_tot,nharm=5)
pcatot=fpca.multi(fd.tot,nharm=5) # un print qui v?rifie que l'acp est bien cod?e: v?rifie que les vecteurs propres sont norm?s ? 1 + composantes principales orthogonales 2 ? 2. Si les composantes sont orthogonales, leur produit est nul



# Sélection des quantiles pour représentation (on s?lectionne la courbe moyenne sur un quantile de chaque axe)
quantpc1=quantile(pcatot$scores[,1],probs=c(0.1,0.5,0.9))
quantpc11=which(pcatot$scores[,1]<=quantpc1[1])
quantpc12=which(pcatot$scores[,1]>=quantpc1[2])
quantpc13=which(pcatot$scores[,1]>=quantpc1[3])

quantpc2=quantile(pcatot$scores[,2],probs=c(0.1,0.5,0.9))
quantpc21=which(pcatot$scores[,2]<=quantpc2[1])
quantpc22=which(pcatot$scores[,2]>=quantpc2[2])
quantpc23=which(pcatot$scores[,2]>=quantpc2[3])

quantpc3=quantile(pcatot$scores[,3],probs=c(0.1,0.5,0.9))
quantpc31=which(pcatot$scores[,3]<=quantpc3[1])
quantpc32=which(pcatot$scores[,3]>=quantpc3[2])
quantpc33=which(pcatot$scores[,3]>=quantpc3[3])

## 2D plot
plot(pcatot$scores[,1],pcatot$scores[,2],xlab="FPC1",ylab="FPC2",cex.lab=1.5)
abline(h=0,lty="dashed",col="gray50")
abline(v=0,lty="dashed",col="gray50")


# Représentation de la déformation (axe par axe)
#### PC1 ####
x11()
par(mfrow=c(2,3))
plot(Tps_int,colMeans(t(eval[,quantpc11,1])),ylim=c(0.65,0.9),pch="-",xlab="Years",ylab="SR")
points(Tps_int,colMeans(t(eval[,quantpc13,1])),pch="+")
points(Tps_int,t(evalmean[,,1]),col="red")

plot(Tps_int,colMeans(t(eval[,quantpc11,2])),ylim=c(0.45,0.85),pch="-",xlab="Years",ylab="Abundance")
points(Tps_int,colMeans(t(eval[,quantpc13,2])),pch="+")
points(Tps_int,t(evalmean[,,2]),col="red")

plot(Tps_int,colMeans(t(eval[,quantpc11,3])),ylim=c(0.44,0.61),pch="-",xlab="Years",ylab="Evenness")
points(Tps_int,colMeans(t(eval[,quantpc13,3])),pch="+")
points(Tps_int,t(evalmean[,,3]),col="red")

#### PC2 ####

plot(Tps_int,colMeans(t(eval[,quantpc21,1])),ylim=c(0.6,0.9),pch="-",xlab="Years",ylab="SR")
points(Tps_int,colMeans(t(eval[,quantpc23,1])),pch="+")
points(Tps_int,t(evalmean[,,1]),col="red")

plot(Tps_int,colMeans(t(eval[,quantpc21,2])),ylim=c(0.35,0.8),pch="-",xlab="Years",ylab="Abundance")
points(Tps_int,colMeans(t(eval[,quantpc23,2])),pch="+")
points(Tps_int,t(evalmean[,,2]),col="red")

plot(Tps_int,colMeans(t(eval[,quantpc21,3])),ylim=c(0.49,0.57),pch="-",xlab="Years",ylab="Evenness")
points(Tps_int,colMeans(t(eval[,quantpc23,3])),pch="+")
points(Tps_int,t(evalmean[,,3]),col="red")

#### PC3 ####
x11()
par(mfrow=c(1,3))
plot(Tps_int,colMeans(t(eval[,quantpc31,1])),ylim=c(0.7,0.9),pch="-",xlab="Years",ylab="SR")
points(Tps_int,colMeans(t(eval[,quantpc33,1])),pch="+")
points(Tps_int,t(evalmean[,,1]),col="red")

plot(Tps_int,colMeans(t(eval[,quantpc31,2])),ylim=c(0.35,0.75),pch="-",xlab="Years",ylab="Abundance")
points(Tps_int,colMeans(t(eval[,quantpc33,2])),pch="+")
points(Tps_int,t(evalmean[,,2]),col="red")

plot(Tps_int,colMeans(t(eval[,quantpc31,3])),ylim=c(0.48,0.58),pch="-",xlab="Years",ylab="Evenness")
points(Tps_int,colMeans(t(eval[,quantpc33,3])),pch="+")
points(Tps_int,t(evalmean[,,3]),col="red")

## représentation de la déformation (quantile par quantile)

# PC1
plot(Tps_int,colMeans(t(eval[,quantpc11,1])),ylim=c(0,1),type="l",xlab="",ylab="",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc11,2])),lty="dashed",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc11,3])),lty="dotted",lwd=2)
legend("bottomleft",legend=c("SR","Abundance","Evenness"),lty=c("solid","dashed","dotted"),bg=NULL,bty="n")
mtext(side=3,text="10%",at=1970,line=0.5,font=2)

plot(Tps_int,colMeans(t(eval[,quantpc12,1])),ylim=c(0,1),type="l",xlab="",ylab="",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc12,2])),lty="dashed",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc12,3])),lty="dotted",lwd=2)
mtext(side=3,text="50%",at=1970,line=0.5,font=2)

plot(Tps_int,colMeans(t(eval[,quantpc13,1])),ylim=c(0,1),type="l",xlab="",ylab="",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc13,2])),lty="dashed",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc13,3])),lty="dotted",lwd=2)
mtext(side=3,text="90%",at=1970,line=0.5,font=2)

# PC2
plot(Tps_int,colMeans(t(eval[,quantpc21,1])),ylim=c(0,1),type="l",xlab="",ylab="",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc21,2])),lty="dashed",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc21,3])),lty="dotted",lwd=2)
mtext(side=3,text="10%",at=1970,line=0.5,font=2)

plot(Tps_int,colMeans(t(eval[,quantpc22,1])),ylim=c(0,1),type="l",xlab="",ylab="",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc22,2])),lty="dashed",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc22,3])),lty="dotted",lwd=2)
mtext(side=3,text="50%",at=1970,line=0.5,font=2)

plot(Tps_int,colMeans(t(eval[,quantpc23,1])),ylim=c(0,1),type="l",xlab="",ylab="",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc23,2])),lty="dashed",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc23,3])),lty="dotted",lwd=2)
mtext(side=3,text="90%",at=1970,line=0.5,font=2)

# PC3
par(mfrow=c(1,3))
plot(Tps_int,colMeans(t(eval[,quantpc31,1])),ylim=c(0,1),type="l",xlab="Years",ylab="Normed variation",lwd=2)
legend("bottomleft",legend=c("SR","Abundance","Evenness"),lty=c("solid","dashed","dotted"),bg=NULL,bty="n")

lines(Tps_int,colMeans(t(eval[,quantpc31,2])),lty="dashed",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc31,3])),lty="dotted",lwd=2)
mtext(side=3,text="10%",at=1970,line=0.5,font=2)

plot(Tps_int,colMeans(t(eval[,quantpc32,1])),ylim=c(0,1),type="l",xlab="Years",ylab="",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc32,2])),lty="dashed",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc32,3])),lty="dotted",lwd=2)
mtext(side=3,text="50%",at=1970,line=0.5,font=2)

plot(Tps_int,colMeans(t(eval[,quantpc33,1])),ylim=c(0,1),type="l",xlab="Years",ylab="",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc33,2])),lty="dashed",lwd=2)
lines(Tps_int,colMeans(t(eval[,quantpc33,3])),lty="dotted",lwd=2)
mtext(side=3,text="90%",at=1970,line=0.5,font=2)

#### see curves for one site ####

toto=locator(n=1)
toto=unlist(toto)

q1=c(-1.065628,-0.8938084)
q2=c(-1.101627, 0.7559334)
q3=c(1.490286, 1.124322)
q4=c(2.048267,  -0.9899099)

x11()
par(mfrow=c(4,3))
for(j in 1:4){
	
toto=get(paste("q",j,sep=""))
res=NULL
for (i in 1:nrow(pcatot$scores))
{
  A=sqrt(sum((pcatot$scores[i,1:2] - toto) ^ 2))
  res=c(res,A)
} # i
pt=which.min(res)

plot(Tps_int,eval[,pt,1],type="l",xlab="Years",ylab="Normed species richness",lwd=2,ylim=c(0,1))
mtext(text=paste("site",j,sep=" "),at=1970,line=0.5,font=2)
plot(Tps_int,eval[,pt,2],type="l",xlab="Years",ylab="Normed Abundance",lwd=2)
plot(Tps_int,eval[,pt,3],type="l",xlab="Years",ylab="Evenness",lwd=2)

} #j



## 2D plot with representative site locations
x11()
plot(pcatot$scores[,1],pcatot$scores[,2],xlab="FPC1",ylab="FPC2",cex.lab=1.5,pch=21,bg="gray80",col="gray80")
abline(h=0,lty="dashed",col="gray50")
abline(v=0,lty="dashed",col="gray50")
points(q1[1],q1[2],pch=21,bg="red",col="red")
text(q1[1],q1[2],pch=21,labels="site 1",col="red",pos=4)
points(q2[1],q2[2],pch=21,bg="red",col="red")
text(q2[1],q2[2],pch=21,labels="site 2",col="red",pos=4)
points(q3[1],q3[2],pch=21,bg="red",col="red")
text(q3[1],q3[2],pch=21,labels="site 3",col="red",pos=4)
points(q4[1],q4[2],pch=21,bg="red",col="red")
text(q4[1],q4[2],pch=21,labels="site 4",col="red",pos=4)

######################################################
## Geographic spread of route score on the axes of the functional pca

xy <- road[,c("Lati","Longi")]
rownames(xy) <- road$coderoute
scores123 <- pcatot$scores[,1:3]
colnames(scores123) <- c("FPC1","FPC2","FPC3")

# selon classif de l'article
rmatch <- cbind(xy[code,],scores123)
rmatch$classif <- NA
rmatch[which(rmatch$FPC1<0 & rmatch$FPC2<0),"classif"] <- "rich losers"
rmatch[which(rmatch$FPC1<0 & rmatch$FPC2>0),"classif"] <- "rich winners"
rmatch[which(rmatch$FPC1>0 & rmatch$FPC2>0),"classif"] <- "poor winners"
rmatch[which(rmatch$FPC1>0 & rmatch$FPC2<0),"classif"] <- "poor losers"

mfpc.st <- st_as_sf(x = rmatch,coords = c("Longi","Lati"),crs= 4269)

UScrop <-
	st_crop(
		USA2,
		xmin = -130,
		xmax = -60,
		ymin = 25,
		ymax = 50
	)

mfpc1.map <- ggplot() +
	geom_sf(data = UScrop) +
	theme_bw() +
	geom_sf(data = mfpc.st, aes(
		size = abs(FPC1),
		color = sign(FPC1),
		alpha = 0.5
	))+ 
	theme(legend.position = "none")+
	theme(plot.margin = margin(0, 0, 0, 0, "pt"))

mfpc2.map <- ggplot() +
	geom_sf(data = UScrop) +
	theme_bw() +
	geom_sf(data = mfpc.st, aes(
		size = abs(FPC2),
		color = sign(FPC2),
		alpha = 0.5
	))+ 
	theme(legend.position = "none")+
	theme(plot.margin = margin(0, 0, 0, 0, "pt"))

mfpc3.map <- ggplot() +
	geom_sf(data = UScrop) +
	theme_bw() +
	geom_sf(data = mfpc.st, aes(
		size = abs(FPC3),
		color = sign(FPC3),
		alpha = 0.5
	))+ 
	theme(legend.position = "none")+
	theme(plot.margin = margin(0, 0, 0, 0, "pt"))

mfpc4.map <- ggplot() +
	theme_bw() +
		geom_sf(data = UScrop) +
	geom_sf(data = mfpc.st, aes(
		color = classif,
		alpha = 0.1
	))+ 
	guides(alpha="none",size = "none",color = guide_legend(override.aes = list(size = 2)))+
	labs(color = "dynamics")+
	scale_color_manual(values = c("rich losers" = "#31688e",
																"rich winners"="#21918c",
                                "poor losers"="#440154",
                                "poor winners" = "#fde725")) +
	theme(plot.margin = margin(0, 0, 0, 0, "pt"))


(mfpc4.map / mfpc1.map / mfpc2.map) + plot_annotation(tag_levels = "a")
ggsave("outputs/map_mfpc.png", width = 20, height = 60, units = "cm")


## Classification des routes
classif=Mclust(pcatot$scores[,1:2])
ray=apply(classif$z,1,max)
ray=ray


## Rééchantillonnage pour représentation

g1=eval[,which(classif$classification==1),]
g2=eval[,which(classif$classification==2),]
g3=eval[,which(classif$classification==3),]

par(mfrow=c(3,1))
rs1=t(apply(g1[,,1],1,quantile,c(0.025,0.25,0.5,0.75,0.975)))
matplot(Tps_int,rs1,col="black",lty=c(3,2,1,2,3),type="l")
lines(Tps_int,colMeans(t(g1[,,1])),col="red")
rs2=t(apply(g2[,,1],1,quantile,c(0.025,0.25,0.5,0.75,0.975)))
matplot(Tps_int,rs2,col="black",lty=c(3,2,1,2,3),type="l")
lines(Tps_int,colMeans(t(g2[,,1])),col="red")
rs3=t(apply(g3[,,1],1,quantile,c(0.025,0.25,0.5,0.75,0.975)))
matplot(Tps_int,rs3,col="black",lty=c(3,2,1,2,3),type="l")
lines(Tps_int,colMeans(t(g3[,,1])),col="red")
par(mfrow=c(1,1))


par(mfrow=c(3,1))
ab1=t(apply(g1[,,2],1,quantile,c(0.025,0.25,0.5,0.75,0.975)))
matplot(Tps_int,ab1,col="black",lty=c(3,2,1,2,3),type="l")
lines(Tps_int,colMeans(t(g1[,,2])),col="red")
ab2=t(apply(g2[,,2],1,quantile,c(0.025,0.25,0.5,0.75,0.975)))
matplot(Tps_int,ab2,col="black",lty=c(3,2,1,2,3),type="l")
lines(Tps_int,colMeans(t(g2[,,2])),col="red")
ab3=t(apply(g3[,,2],1,quantile,c(0.025,0.25,0.5,0.75,0.975)))
matplot(Tps_int,ab3,col="black",lty=c(3,2,1,2,3),type="l")
lines(Tps_int,colMeans(t(g3[,,2])),col="red")
par(mfrow=c(1,1))


par(mfrow=c(3,1))
eq1=t(apply(g1[,,3],1,quantile,c(0.025,0.25,0.5,0.75,0.975)))
matplot(Tps_int,eq1,col="black",lty=c(3,2,1,2,3),type="l")
lines(Tps_int,colMeans(t(g1[,,3])),col="red")
eq2=t(apply(g2[,,3],1,quantile,c(0.025,0.25,0.5,0.75,0.975)))
matplot(Tps_int,eq2,col="black",lty=c(3,2,1,2,3),type="l")
lines(Tps_int,colMeans(t(g2[,,3])),col="red")
eq3=t(apply(g3[,,3],1,quantile,c(0.025,0.25,0.5,0.75,0.975)))
matplot(Tps_int,eq3,col="black",lty=c(3,2,1,2,3),type="l")
lines(Tps_int,colMeans(t(g3[,,3])),col="red")
par(mfrow=c(1,1))



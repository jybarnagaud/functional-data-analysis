## Script univariate data ##
## Date : 13 novembre 2018 ##

### essai git
## Packages ##
require(fda)
require(lattice)

## Data ##
setwd("D:/PROJETS/PROJET_CIRCE/MS_BBS_shape_of_trends/functional_data_analysis/data")
data=read.csv("Prodon_GCB_2017_Malpolon.csv",sep=";")


#### Tri ####
Species=by(data[,-1],data[,1],list) # Tri de la matrice par espèce sous forme de list

Species_year=lapply(Species,function(x) by(x[,11],x[,3],list)) # Tri des jours juliens selon années pour chaque espèce, list de list : premier élément correspond à l'espèce, le deuxième à l'année

## Vérif cohérence avec papier : espèce Alyobs année 2014
which(cumsum(rep(1/length(Species_year[[1]][[32]]),length(Species_year[[1]][[32]])))>=0.05)[1] 
sort(Species_year[[1]][[32]])[9]

## On retire les espèces qui ne sont pas échantillonnées sur tout l'intervalle d'étude
lg=sapply(Species_year,length)
Species_year=Species_year[-which(lg!=32)]

#### Type d'espèce ####
ord.species=c("AMPH","REPT","AMPH","AMPH","REPT","REPT","REPT","REPT","AMPH","REPT","REPT","AMPH","REPT","REPT","REPT",
							"AMPH","AMPH","REPT","REPT","REPT","REPT","AMPH","REPT","AMPH","REPT","REPT","AMPH","REPT","REPT","REPT","REPT")

#### Boucle d'extraction des données ####
mat_first=NULL # Matrice des dates (julien) de première apparition par espèce (sauf 5%)
nsp=length(Species_year)
ny=length(Species_year[[1]])
for (i in 1:nsp)
{
	vect=NULL
	for (k in 1:ny)
	{
		A=which(cumsum(rep(1/length(Species_year[[i]][[k]]),length(Species_year[[i]][[k]])))>=0.05)[1]
		vect=c(vect,sort(Species_year[[i]][[k]])[A])
	}
mat_first=rbind(mat_first,vect)
}
rm(vect)

rownames(mat_first)=names(Species_year)
colnames(mat_first)=names(Species_year[[1]])

write.table(mat_first,file="data_for_univariate_analysis.txt",append=FALSE,sep="\t",row.names=T)

#### Approximation des données ####
interval=as.numeric(colnames(mat_first))
myb=create.bspline.basis(rangeval=c(1983,2014),nbasis=6) # Définition des fonctions de base (B-splines)
fda_first_tot=Data2fd(argvals=interval,y=t(mat_first),myb)
fda_first_amph=Data2fd(argvals=interval,y=t(mat_first)[,which(ord.species=="AMPH")],myb)
fda_first_rept=Data2fd(argvals=interval,y=t(mat_first)[,which(ord.species=="REPT")],myb)
mat_eval=eval.fd(interval,fda_first_tot)


#### Vérification des approximations ####
par(mfrow=c(2,3))
nc=1
for( nc in 1:6)
{
plot(interval,mat_first[nc,],type="p")
points(interval,mat_eval[,nc],type="l",col="red")
}
dev.off()

#### ACP des courbes ####
pca_first_rept=pca.fd(fda_first_rept,nharm=5) # nharm = 5, 5 composantes principales, ACP toutes les espèces

plot(pca_first_rept$scores,type="n",xlab="FPC1",ylab="FPC2",bty="n",tcl=-0.2,las=1)
text(pca_first_rept$scores,labels=colnames(t(mat_first)[,which(ord.species=="REPT")]),cex=0.8)
abline(h=0,lty="dotted",col="gray70")
abline(v=0,lty="dotted",col="gray70")

plot(pca_first_rept,harm=1)
plot(pca_first_rept,harm=2)

pca_first_amph=pca.fd(fda_first_amph,nharm=5) # nharm = 5, 5 composantes principales, ACP toutes les espèces
plot(pca_first_amph$scores,pch=21,type="n")
text(pca_first_amph$scores,labels=names(Species_year)[which(ord.species=="AMPH")])
abline(v=0)
abline(h=0)
plot(pca_first_amph)

pca_first_rept=pca.fd(fda_first_rept,nharm=5) # nharm = 5, 5 composantes principales, ACP toutes les espèces
plot(pca_first_rept$scores,pch=21,type="n")
text(pca_first_rept$scores,labels=names(Species_year)[which(ord.species=="REPT")])
abline(v=0)
abline(h=0)
plot(pca_first_rept)


#### Classification des espèces selon la forme des courbes ####
classif_first_tot=hclust(dist(pca_first_rept$scores[,1:2]))
plot(classif_first_tot,labels=names(Species_year))


classif_first_amph=hclust(dist(pca_first_amph$scores[,1:2]))
plot(classif_first_amph,labels=names(Species_year)[which(ord.species=="AMPH")])


classif_first_rept=hclust(dist(pca_first_rept$scores[,1:2]))
plot(classif_first_rept,labels=names(Species_year)[which(ord.species=="REPT")])

### Figure 2 ###
source("eval.ope.R")
par(mfrow=c(2,1))
mean_first=mean.fd(fda_first_rept)
plot(interval,eval.fd(interval,mean_first),type="l",xlab="Years",ylab="Julian date",bty="l",las=1,lwd=2)
mtext(text="(a)",font=2,at=1980,line=2)

sd_first=sd.fd(fda_first_rept)
plot(interval,eval.fd(interval,sd_first),type="l",xlab="Years",ylab="Deviation (days)",bty="l",las=1,lwd=2)
mtext(text="(b)",font=2,at=1980,line=2)

ope_cor_first=eval.ope(interval,myb,fda_first_rept$coef,cor=TRUE)
contourplot(ope_cor_first)


									
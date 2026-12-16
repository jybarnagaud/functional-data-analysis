plot.pca.multi = function (x,harm = 1,nvar=c(1,2) ,nx = 128,ylab="",ylim1="",ylim2="", fac=0)
{
  pcafd = x
  harmfd=pcafd[[1]]
  basisfd = harmfd$basis
  nbasis = basisfd$nbasis
  rangex = basisfd$rangeval
  argvals = seq(rangex[1], rangex[2], length = nx)
  fdmat = eval.fd(argvals, harmfd)
  meanmat = eval.fd(argvals, pcafd$meanfd)
  dimfd = dim(fdmat)
  nharm = dimfd[2]
  nfd=dimfd[3]
  iharm = harm
  
  vecharm1 = fdmat[, iharm,nvar[1]]
  vecharm2 = fdmat[,iharm,nvar[2]]
  if (fac==0)
  {fac = sqrt(pcafd$values[iharm])}
  else {fac = sqrt(pcafd$values[iharm])/fac}
  pcmat1 = cbind(meanmat[,,nvar[1]] + fac * vecharm1, meanmat[,,nvar[1]] - 
                     fac * vecharm1)
  pcmat2 = cbind(meanmat[,,nvar[2]] + fac * vecharm2, meanmat[,,nvar[2]] - 
                   fac * vecharm2) 
  #percentvar = round(100 * pcafd$varprop[iharm], 1)
  par(mfrow=c(1,2))
  pos=which(pcmat1[,1]<=0)
  pcmat1[pos,1]=0
  pos=which(pcmat1[,2]<=0)
  pcmat1[pos,2]=0
  if(ylim1=="") {ylim=c((min(apply(pcmat1,2,min))-0.1*min(pcmat1[,2])),(max(apply(pcmat1,2,max))+0.1*max(pcmat1[,1])))}
  else {ylim=ylim1}
  it=(nbasis*(nvar[1]-1))+1
  percentvar=round(100*sum(abs(pcafd$vecprop[it:(nbasis*nvar[1]),iharm]))/sum(abs(pcafd$vecprop[,iharm])),1)
  plot(argvals, meanmat[,,nvar[1]], type = "l", xlab = paste("PC", iharm, "(",percentvar,"%)"),
       ylab= ylab, ylim=ylim,
       main ="",cex.lab=1.3)
  points(argvals, pcmat1[, 1], pch = "+")
  points(argvals, pcmat1[, 2], pch = "-")
  pos=which(pcmat2[,1]<=0)
  pcmat2[pos,1]=0
  pos=which(pcmat2[,2]<=0)
  pcmat2[pos,2]=0
  if(ylim2=="") {ylim=c((min(apply(pcmat2,2,min))-0.1*min(pcmat2[,2])),(max(apply(pcmat2,2,max))+0.1*max(pcmat2[,1])))}
  else {ylim=ylim2}
  it=(nbasis*(nvar[2]-1))+1
  percentvar=round(100*sum(abs(pcafd$vecprop[it:(nbasis*nvar[2]),iharm]))/sum(abs(pcafd$vecprop[,iharm])),1)
  plot(argvals, meanmat[,,nvar[2]], type = "l" , xlab = paste("PC", iharm, "(",percentvar,"%)"),
       ylab= ylab,ylim =ylim, 
       main ="",cex.lab=1.3)
  points(argvals, pcmat2[, 1], pch = "+")
  points(argvals, pcmat2[, 2], pch = "-")
  par(mfrow=c(1,1))
}
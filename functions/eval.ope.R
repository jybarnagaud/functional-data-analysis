###############################################
## Fonction pour évaluer opérateur var-covar ##
###############################################

eval.ope=function(evalarg,basisfd,Xfdcoefs,Yfdcoefs=NULL,cor=FALSE){
  Xfdcoefs=t(Xfdcoefs)
  mX=apply(Xfdcoefs,2,mean)
  Xfdcoefs=sweep(Xfdcoefs,2,mX,"-")
  nobs=nrow(Xfdcoefs)
  ncoefs=ncol(Xfdcoefs)
  basismat <- eval.basis(evalarg, basisfd)
  
  if(is.null(Yfdcoefs)){
    V=(nobs-1)/nobs*var(Xfdcoefs)
    normX <- 1/sqrt(diag(basismat %*% V %*% t(basismat)))
    normY <- normX
  }
  if(!is.null(Yfdcoefs)){
    Yfdcoefs=t(Yfdcoefs)
    mY=apply(Yfdcoefs,2,mean)
    Yfdcoefs=sweep(Yfdcoefs,2,mY,"-")
    mat=cbind(Xfdcoefs,Yfdcoefs)
    V=(nobs-1)/nobs*var(mat)
    normX <- 1/sqrt(diag(basismat %*% V[1:ncoefs,1:ncoefs] %*% t(basismat)))
    normY <- 1/sqrt(diag(basismat %*% V[(ncoefs+1):(2*ncoefs),(ncoefs+1):(2*ncoefs)] %*% t(basismat)))
    V=V[1:ncoefs,(ncoefs+1):(2*ncoefs)]
  }
  if(cor){
    norm <- outer(normX,normY,"*")
    evalbifd <- basismat %*% V %*% t(basismat) * norm
  }
  if(!cor){
    evalbifd <-evalbifd <- basismat %*% V %*% t(basismat)
  }
  
  return(evalbifd)
}

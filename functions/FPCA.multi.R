fpca.multi=function (fdobj, nharm = 2, centerfns = TRUE) 
{
  if (!(inherits(fdobj, "fd"))) 
    stop("Argument FD  not a functional data object.")
  meanfd = mean.fd(fdobj)
  nfd=dim(fdobj$coefs)[3]
  coef=NULL
  for (i in 1:nfd)
  {
    coef=cbind(coef,t(fdobj$coefs[,,i]))
  }
  nobs = nrow(coef)
  
  coefm = apply(coef,2,mean)
  if (centerfns) {
    coef=sweep(coef,2,coefm,"-")
  }
  basisobj = fdobj$basis
  nbasis = basisobj$nbasis
  type = basisobj$type
  nul = matrix(0,nbasis,nbasis)
  W = matrix(0,nbasis*nfd,nbasis*nfd)
  it=1
  for (i in 1:nfd)
  {
    W[it:(nbasis*i),it:(nbasis*i)]=eval.penalty(basisobj)
    it=(nbasis*i)+1
  }
  W = (W + t(W))/2                      # pour qu'elle soit vraiment symétrique et pas approximé
  Wdem = chol(W)                        # t(L)L=W, chol calcule un L
  Wdeminv = solve(Wdem)                 # prends l'inverse
  V=crossprod(coef)/nobs
  iner=numeric()
  for (i in 1:nfd)
  {
    fdobjfda=fdobj
    fdobjfda$coefs=fdobjfda$coefs[,,i]
    iner[i]=sum(pca.fd(fdobjfda)$values)
  }
  M = rep(1/iner,each=nbasis)
  Mdem=diag(sqrt(M))
  Mdeminv=diag(1/sqrt(M))
  M=Mdem^2
  V=Mdem%*%Wdem%*%V%*%t(Wdem)%*%Mdem
  res = eigen(V)
  res$pc = coef%*%t(Wdem)%*%Mdem%*%res$vectors
  eigvalc = res$values
  varprop = eigvalc[1:nharm]/sum(eigvalc)
  eigvecc = as.matrix(res$vectors[, 1:nharm])
  harmcoef = Mdeminv%*%Wdeminv%*%eigvecc
  pcafd = list(fdobj,eigvalc, res$pc, varprop, eigvecc,meanfd)
  class(pcafd) = "pca.fd"
  names(pcafd) = c("fdobj", "values", "scores", "varprop", "vecprop", 
                    "meanfd")
  for (i in 1:nharm)
  {
    verif=t(harmcoef[,i])%*%W%*%M%*%harmcoef[,i]
    cat(paste("Vecteurs propres normés pour métrique WM :",verif),fill=TRUE)
    if (i<nharm)
    {
      verif= crossprod(res$pc[,i],res$pc[,i+1])/nobs
      cat(paste("Composantes principales orthogonales 2 à 2 :",verif),fill=TRUE)
    }
  }
  
  return(pcafd)
}
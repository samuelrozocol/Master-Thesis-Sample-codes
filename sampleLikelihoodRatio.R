#Function to generate samples from the likelihood ratio static
#Z = is the random component matrix
#sim =  chi.sq(1) simulated random variables
#A = matrix A such that A'A= I(n-d) and AA'=I(n)-X(X'X)^-1(X') where X is the fixed effect matrix
#lambda=grid of values to compute the maximization procedure.
#out<-maximized value of the function fn without the term independent of lambda


samp.lik<-function(Z,sim,A,lambda){
  n.grid<-length(lambda)
  n<-dim(A)[1]
  p<-dim(Z)[2]
  Mi<-Z%*%t(Z)
  J<-dim(sim)[2]
  eig.Xi<-as.matrix(eigen(Mi,symmetric=TRUE,only.values = TRUE)$values[1:p])
  e.mu<-eigen(t(A)%*%Mi%*%A,symmetric=TRUE)
  eig.mu<-as.matrix(e.mu$values)
  B<-e.mu$vectors
  eig.mu[(p+1):(n-p)]<-0
  log.V<-rowSums(log(as.matrix(lambda)%*%t(eig.Xi)+1))
  lratio.s<-matrix(-1000,nrow=n.grid,ncol=J) #guarda el likelihood statistic simulado
  sum1<-n*log(colMeans(sim^2))
 
  mmult<-(t(B)%*%sim)^2
  for (k in 1:n.grid){
    lam.mu<-(1/(1+lambda[k]*eig.mu))%*%rep(1,J)
    f<-as.matrix(sum1-n*log(colMeans(mmult*lam.mu))-log.V[k])
    #lratio.s<-apply(rbind(lratio.s,t(f)),2,max)
    lratio.s[k,]<-f
  }
  
  list(lik=apply(lratio.s,2,max))
  
}


#function to compute the likelihood ratio test maximizing over lambda
lik.rat<-function(Z,y,A,lambda,eXi,mB,eMu){
  n.grid<-length(lambda)
  if (is.null(dim(y))){
    J<-1
  }
  else {
    J<-dim(y)[2]
  }
  n<-dim(Z)[1]
  
  p<-dim(Z)[2]
  if (missing(eXi)&missing(mB)&missing(eMu)){
    Mi<-Z%*%t(Z)
    eig.Xi<-as.matrix(eigen(Mi,symmetric=TRUE,only.values = TRUE)$values[1:p])
    e.mu<-eigen(t(A)%*%Mi%*%A,symmetric=TRUE)
    eig.mu<-as.matrix(e.mu$values)
    B<-e.mu$vectors
    eig.mu[(p+1):(n-p)]<-0
  }
  else{
    eig.Xi<-eXi
    eig.mu<-eMu
    B<-mB
  }
  log.V<-rowSums(log(as.matrix(lambda)%*%t(eig.Xi)+1))
  lratio.s<-matrix(-1000,nrow=n.grid,ncol=J) #guarda el likelihood statistic simulado
  mult<-((t(B)%*%t(A)%*%y)^2)
  for (k in 1:n.grid){
    lam.mu<-(1/(1+lambda[k]*eig.mu))%*%rep(1,J)
    f<-as.matrix(-n*log(colMeans(mult*lam.mu))-log.V[k])
    lratio.s[k,]<-t(f)
  }
  list(lik=apply(lratio.s,2,max),e.Xi=eig.Xi,emu=eig.mu,B=B)
  #list(lik=lratio.s,e.Xi=eig.Xi,emu=eig.mu,B=B)
}


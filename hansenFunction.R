#Compute the Hansen methodology using Wald and Rao test methods
#For a fixed threshold phi gives a sample of the wald and rao test statistics

hansen.emp<-function(Xmat,sim,Xinv){
  n<-dim(Xmat)[1]
  R<-rbind(matrix(rep(0,p*p),nrow=p,ncol=p),diag(p))
  
  #saving the values of the wald statistic
  J<-dim(sim)[2]
  
  Xr<-Xmat
  X<-Xr[,1:p]
  X2<-Xr[,((p+1):(2*p))]
  e.est<-sim-X%*%Xinv%*%t(X)%*%sim
  X2e<-t(X2)%*%e.est
  D<-solve(t(X2)%*%X2-t(X2)%*%X%*%Xinv%*%t(X)%*%X2)
  
  m<-t(Xr)%*%Xr
  m.inv<-solve(m/n)
  vn.inv<-solve(t(R)%*%m.inv%*%R)
    
  #simulations
  
  Sn<-(1/sqrt(n))*t(Xr)%*%sim
  wald.phi<-colSums((t(R)%*%m.inv%*%Sn)*(vn.inv%*%(t(R)%*%m.inv%*%Sn)))
  lm.phi<-colSums(X2e*(D%*%X2e))
  
  out<-list(wald=wald.phi,lm=lm.phi)  
  
}

hansen.est<-function(Xmat,y,Xinv){
  n<-dim(Xmat)[1]
  R<-rbind(matrix(rep(0,p*p),nrow=p,ncol=p),diag(p))
  
  #saving the values of the wald statistic
  J<-dim(y)[2]
  Xr<-Xmat
  X<-Xr[,1:p]
  X2<-Xr[,((p+1):(2*p))]
  e.est<-y-X%*%Xinv%*%t(X)%*%y
  sigma<-colMeans(e.est^2)
  X2e<-t(X2)%*%e.est
  D<-solve(t(X2)%*%X2-t(X2)%*%X%*%Xinv%*%t(X)%*%X2)
  
  m<-t(Xr)%*%Xr
  beta<-solve(m)%*%t(Xr)%*%y
  error<-y-Xr%*%beta
  var<-colMeans(error^2)
  m.inv<-solve(m/n)
  vn.inv<-solve(t(R)%*%m.inv%*%R)
  wald<-(n/var)*colSums((t(R)%*%beta)*(vn.inv%*%t(R)%*%beta))
  lm<-colSums((X2e)*(D%*%X2e))/sigma
  
  
  #out<-list(maxRej=rej.m,avgRej=rej.a,max=max.wald,avg=avg.wald)  
  out<-list(wald=wald,lm=lm,var=var)  
  
}

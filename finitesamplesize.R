#script para correr las simulaciones con el psi hat de acuerdo a las correcciones de la profe

#Method to run the power curves comparing hansen methods and likelihood ratio

#Create the data


#Generate the data X,q all normal distributed (0,1), sample size n. Choose betas
n<-169
beta1<-c(-3.21,0.51,0.93,0.38)
beta2<-c(2.14,0.3,0.18,0.16)
delta<-beta2-beta1
p<-length(beta1)



#X<-matrix(c(rep(1,n),rnorm((p-1)*n)),n,p)
#q<-rnorm(n)


X<-x
q<-x[,3]
q.ord<-order(q)


#########################################################################################################################
#Generate the empirical distribution of the test statistics

J<-5000 #number of samples for the empirical distribution

#Likelihood ratio 

#grid for the computation of the likelihood statistic
lambda<-exp(seq(-12,12,0.12))
lambda[1]<-0
n.grid<-length(lambda)


#construct matrix A for the empirical distribution
M<-diag(n)-X%*%solve(t(X)%*%X)%*%t(X)
e.M<-eigen(M,symmetric = TRUE)
A<-e.M$vectors[,1:(n-p)]
M.inv<-solve(t(X)%*%X)

#simulation parameters

sim<-matrix(rnorm((n-p)*J,mean=0,sd=1),n-p,J)

#generate the empirical distribution of the likelihood ratio statistic
source("C:\\Users\\Samuel\\Documents\\Master Msc\\SoSe 2017\\tesis\\R\\sampleLikelihoodRatio.R")
Xi<-X
max.emp<-matrix(-1000,nrow=1,ncol=J)
avg.emp<-matrix(0,nrow=1,ncol=J)
exp.emp<-matrix(0,nrow=1,ncol=J)
for (i in 1:n){
  s.phi<-samp.lik(Xi,sim,A,lambda)$lik
  max.emp<-apply(rbind(max.emp,s.phi),2,max)
  avg.emp<-avg.emp+s.phi/n
  exp.emp<-exp.emp+exp(s.phi/2)/n
  next.q<-q.ord[i]
  Xi[next.q,]<-0
  print(i)
}
exp.emp<-log(exp.emp)

# Asymptotic Wald and Rao tests 


#restrict the parameter space Phi so that Xphi'Xphi has inverse 
#percentiles according to hansen article q1=0.15 q2=0.85
per1.q<-0.15
per2.q<-0.85
#per1.q<-p/n
#per2.q<-1-per1.q
phi.range<-round(c(per1.q*n,per2.q*n))
range<-phi.range[2]-phi.range[1]
X2r<-X
X2r[q.ord[1:phi.range[1]],]<-0
sim<-matrix(rnorm(n*J),nrow=n,ncol=J)
Xr<-cbind(X,X2r)
Xinv<-solve(t(X)%*%X)

#empirical distribution
source("C:\\Users\\Samuel\\Documents\\Master Msc\\SoSe 2017\\tesis\\R\\hansenFunction.R")
wmax.emp<-matrix(-1000, nrow=1, ncol = J)
wavg.emp<-matrix(0, nrow=1, ncol = J)
wexp.emp<-matrix(0, nrow=1, ncol = J)
lmax.emp<-matrix(0, nrow=1, ncol = J)
lavg.emp<-matrix(0, nrow=1, ncol = J)
lexp.emp<-matrix(0, nrow=1, ncol = J)
matriz.emp<-matrix(0, nrow=range, ncol = J)

for (i in 1:range){
  emp<-hansen.emp(Xr,sim,Xinv)
  wmax.emp<-apply(rbind(wmax.emp,emp$wald),2,max)
  wavg.emp<-wavg.emp+emp$wald/n
  wexp.emp<-wexp.emp+exp(emp$wald/2)/n
  lmax.emp<-apply(rbind(lmax.emp,emp$lm),2,max)
  lavg.emp<-lavg.emp+emp$lm/n
  lexp.emp<-lexp.emp+exp(emp$lm/2)/n
  matriz.emp[i,]<-emp$wald
  #Choose the new row
  new.r<-q.ord[phi.range[1]+i]
  Xr[new.r,(p+1):(2*p)]<-0
}
lexp.emp<-log(lexp.emp)
wexp.emp<-log(wexp.emp)


########################################################################################################################

#generate the test statistics to compute the power

#empirical distributions

#Likelihood test
max.dist<-ecdf(max.emp)
avg.dist<-ecdf(avg.emp)
exp.dist<-ecdf(exp.emp)

#asymptotic Wald
wmax.dist<-ecdf(wmax.emp)
wavg.dist<-ecdf(wavg.emp)
wexp.dist<-ecdf(wexp.emp)

#Asymptotic Rao
lmax.dist<-ecdf(lmax.emp)
lavg.dist<-ecdf(lavg.emp)
lexp.dist<-ecdf(lexp.emp)

#Calculation of the signal to noise ratio under H1 to fix the variance of the error

#H1
beta1<-c(-3.21,0.51,0.93,0.38)
beta2<-c(2.14,0.3,0.18,0.16)
delta<-beta2-beta1
p<-length(beta1)

phi.r<-qnorm(0.15) #threshold
ind<-(q>phi.r)+0
X2<-diag(q>phi.r)%*%X

varX<-diag(p)
varX[1,1]<-0
pr<-pnorm(phi.r)
varf<-t(beta1)%*%varX%*%beta1+(1-pr)*t(delta)%*%varX%*%delta+pr*delta[1]^2+2*(1-pr)*t(beta1)%*%varX%*%delta
snr<-2
sde<-sqrt(varf)/snr



#number of scenarios to run
n.esc<-1
deltav<-seq(0,2.55,0.17)
num.del<-length(deltav)
lik.power<-matrix(0,nrow = num.del,ncol=3)
w.power<-matrix(0,nrow = num.del,ncol=3)
lm.power<-matrix(0,nrow = num.del,ncol=3)
beta2<-beta1
for (k in 1:1){
  step<-deltav[k]/sqrt(p)
  beta2<-beta1+step
  #beta2<-beta1+0.4
  
  delta<-beta2-beta1
  error<-matrix(rnorm(n*n.esc,mean=0,sd=sde),n,n.esc)
  y.mat<-(X%*%beta1+X2%*%delta)%*%rep(1,n.esc)+error
  y.mat<-y
  
  #likelihood ratio test
  
  sigma.zero.m<-colMeans((t(A)%*%y.mat)^2)
  Xi<-X
  t1<-Sys.time()
  max.esc<-matrix(0,nrow=1,ncol=n.esc)
  avg.esc<-matrix(0,nrow=1,ncol=n.esc)
  exp.esc<-matrix(0,nrow=1,ncol=n.esc)
  matriz.esc<-matrix(0,nrow=n,ncol=n.esc)
  
  for (j in 1:n){
    lik<-n*log(sigma.zero.m)+lik.rat(Xi,y.mat,A,lambda)$lik
    #lik<-as.matrix(rep(1,201))%*%(n*log(sigma.zero.m))+lik.rat(Xi,y.mat,A,lambda)$lik
    matriz.esc[j,]<-lik
    next.q<-q.ord[j]
    Xi[next.q,]<-0
    #print(j)
  }
  max.esc<-apply(matriz.esc,2,max)
  avg.esc<-colMeans(matriz.esc)
  exp.esc<-colMeans(exp(matriz.esc/2))
  esc.2<-Sys.time()-t1
  exp.esc<-log(exp.esc)
  
  pvaluesmax<-1-max.dist(max.esc)
  pvaluesmean<-1-avg.dist(avg.esc)
  pvaluesexp<-1-avg.dist(exp.esc)
  
  lik.power[k,]<-c(mean(pvaluesmax<0.05),mean(pvaluesmean<0.05),mean(pvaluesexp<0.05))
  
  #Asymptotic Wald and Rao Tests
  X2r<-X
  X2r[q.ord[1:phi.range[1]],]<-0
  Xr<-cbind(X,X2r)
  
  wmax.esc<-matrix(-1000, nrow=1, ncol = n.esc)
  wavg.esc<-matrix(0, nrow=1, ncol = n.esc)
  wexp.esc<-matrix(0, nrow=1, ncol = n.esc)
  lmax.esc<-matrix(0, nrow=1, ncol = n.esc)
  lavg.esc<-matrix(0, nrow=1, ncol = n.esc)
  lexp.esc<-matrix(0, nrow=1, ncol = n.esc)
  matriz.escW<-matrix(0, nrow=range, ncol = n.esc)
  matriz.escLM<-matrix(0, nrow=range, ncol = n.esc)
  matriz.var<-matrix(0, nrow=range, ncol = n.esc)
  for (i in 1:range){
    esc<-hansen.est(Xr,y.mat,Xinv)
    matriz.escW[i,]<-esc$wald
    matriz.escLM[i,]<-esc$lm
    #matriz.var[i,]<-esc$var
    wmax.esc<-apply(rbind(wmax.esc,esc$wald),2,max)
    wavg.esc<-wavg.esc+esc$wald/n
    wexp.esc<-wexp.esc+exp(esc$wald/2)/n
    lmax.esc<-apply(rbind(lmax.esc,esc$lm),2,max)
    lavg.esc<-lavg.esc+esc$lm/n
    lexp.esc<-lexp.esc+exp(esc$lm/2)/n
    
    #Choose the new row
    new.r<-q.ord[phi.range[1]+i]
    Xr[new.r,(p+1):(2*p)]<-0
  }
  
  lexp.esc<-log(lexp.esc)
  wexp.esc<-log(wexp.esc)
  
  pvalueswmax<-1-wmax.dist(wmax.esc)
  pvalueswmean<-1-wavg.dist(wavg.esc)
  pvalueswexp<-1-wexp.dist(wexp.esc)
  
  w.power[k,]<-c(mean(pvalueswmax<0.05),mean(pvalueswmean<0.05),mean(pvalueswexp<0.05))
  
  
  pvalueslmax<-1-lmax.dist(lmax.esc)
  pvalueslmean<-1-lavg.dist(lavg.esc)
  pvalueslexp<-1-lexp.dist(lexp.esc)
  
  lm.power[k,]<-c(mean(pvalueslmax<0.05),mean(pvalueslmean<0.05),mean(pvalueslexp<0.05))
  print(k)
}

#prueba<-sort(q)
#prueba<-prueba[-c(1,2,3,499,498,497)]
#pdf("~/Master Msc/SoSe 2017/tesis/Documento/waldcurvepsi90.pdf", height=6, width=8)
#plot(prueba[1:490],matriz.escW[1:490,10],type="s",xlab=expression(psi), ylab=expression(W(psi)))
#lines(prueba[1:490],rep(5.878,490),col="red",lty=2)
#text(1.281,0, col="black", labels=expression(psi[0]), pos=4)
#text(1.065,8, col="blue", labels=expression(15~"%"), pos=2)
#text(-1.005,8, col="blue", labels=expression(15~"%"), pos=2)
#abline(v=1.035, col="blue",lty=2)
#abline(v=-1.035, col="blue",lty=2)
#abline(v=phi.r, col="green4",lty=2)
#dev.off()

#maxWsort<-sort(max.emp)
#max.emp_cdf<-1:length(maxWsort)/length(maxWsort)
#maxWsort[which(max.emp_cdf >= 0.95)[1]]
#qnorm(0.15)
#-1.036
lik.power
w.power
lm.power
##########################################################################################

#curves with \hat \psi

library(nlme)
grid<-sort(q)
grid.differences<-c(diff(grid),0)
group<-factor(rep(1,n))
q.sort<-sort(q)
psi.power<-rep(-1,num.del)
psi.emp<-matrix(0,nrow=n-1,ncol=J)

for (h in 1:1){
  step<-deltav[h]/sqrt(p)
  beta2<-beta1+step
  
  delta<-beta2-beta1
  error<-matrix(rnorm(n*n.esc,mean=0,sd=sde),n,n.esc)
  y.mat<-(X%*%beta1+X2%*%delta)%*%rep(1,n.esc)+error
  sigma.zero.m<-colMeans((t(A)%*%y.mat)^2)
  #calculation of the \psi estimator
  #likelihood ratio test
  #posterior distribution of psi
  p.eB<-vector()
  #psi estimator for each escenario
  empirical.Bayes.estimate<-vector()
  #likelihood test with estimated psi, saves the value of the test statistic for each of the possible cases (only finite different matrices X_i)
  lik.psi.est<-matrix(0,n.esc,2)
  
  #counts the number of \hat(\psi) that fall between q_i's so only the necessary steps are calculated
  count.old<-rep(0,n-1)
  count.new<-rep(0,n-1)
  range.psi<-rep(0,n-1)
  pv.act<-rep(0,n.esc)
  
  #calculation of the psi hat
  for (k in 1:n.esc){
    Xi<-X
    for (j in 1:n){
      y.vector<-y.mat[,k]
      lme.fit<-lme(y.vector~X-1,random=list(group=pdIdent(~Xi-1)))
      if(j==1){
        p.eB[j]<-1
        const<-lme.fit$logLik
      }
      else{
        p.eB[j]<-exp(lme.fit$logLik-const)
      }
      next.q<-q.ord[j]
      Xi[next.q,]<-0
      #print(j)
    }
    
    empirical.Bayes.estimate[k]<-{sum(grid*p.eB*grid.differences,na.rm=T)/
        sum(p.eB*grid.differences,na.rm = T)}
    count.old<-count.new
    count.new<-hist(empirical.Bayes.estimate,breaks=q.sort,plot = FALSE)$counts
    new.psi.r<-which(count.new-count.old==1,arr.ind=TRUE)
    
    #computes the likelihood estimator using the psi hat just calculated
    Xi<-X
    Xi[q.ord[1:new.psi.r],]<-0
    lik.psi.est[k,1]<-n*log(sigma.zero.m[k])+lik.rat(Xi,y.mat[,k],A,lambda)$lik
    lik.psi.est[k,2]<-new.psi.r
    
    if(range.psi[new.psi.r]==0){
      range.psi[new.psi.r]<-range.psi[new.psi.r]+1
      
    }
  }
  
  #compute the empirical distribution for the needed cases
  
  index.psi<-which(range.psi!=0)
  num.emp<-length(index.psi)
  
  
  #grid for the computation of the likelihood statistic
  lambda<-exp(seq(-12,12,0.12))
  lambda[1]<-0
  n.grid<-length(lambda)
  
  #simulation parameters
  #J=5000
  sim<-matrix(rnorm((n-p)*J,mean=0,sd=1),n-p,J)
  
  #generate the empirical distribution of the likelihood ratio statistic
  Xi<-X
  
  for (i in 1:num.emp){
    ind.psi.act<-index.psi[i]
    if(sum(psi.emp[ind.psi.act,]==0)){
      Xi[q.ord[1:ind.psi.act],]<-0
      s.phi<-samp.lik(Xi,sim,A,lambda)$lik
      psi.emp[ind.psi.act,]<-s.phi
      Xi<-X
    }
    emp.act<-ecdf(psi.emp[ind.psi.act,])
    index.range<-which(lik.psi.est[,2]==ind.psi.act,arr.ind = TRUE)
    pv.act[index.range]<-1-emp.act(lik.psi.est[index.range,1])
    #print(i)
  }
  psi.power[h]<-mean((pv.act<0.05))
  print(h)
}


# R code for obtaining confidence intervals for \tau in binary experiments. Let (n11,n10,n01,n00) denote the observed table,  
# alpha denote the significance level, 
# nperm denote the upper bound of number of randomizations to perform for each hypothesis test, which can be Inf if we want to consider all n \choose m randomizations for each hypothesis test.


# 1) combin_exact_CI(n11,n10,n01,n00, alpha) gives the confidence interval obtained by combining confidence interval for N_{+1} and N_{1+}, described in Section 2.1;

# 2) N_plus1_exact_CI(n11,n10,n01,n00, alpha) gives the confidence interval obtained by the confidence for N_{+1}, described in Section 2.2;

# 3)  tau_twoside(n11, n10, n01, n00, alpha, nperm) gives the confidence interval obtained by inverting randomization tests with test statistic |tau_hat-tau|, described in Section 3;

# 4) tau_lower_oneside(n11, n10, n01, n00, alpha, nperm) gives the confidence interval obtained by inverting randomization tests with test statistic tau_hat, described in Section A.1.

# Required R package: RI2by2

## We thank Professor Weizhen Wang for providing the R code for his HyperGeometric confidence interval.



library(RI2by2)


pval_one_lower <- function(n, m, N, Z_all, tau_obs){
  n_Z_all = dim(Z_all)[1]
  dat = matrix(NA, nrow=n, ncol=2)
  if(N[1]>0){
    dat[1:N[1],]=1
  }
  if(N[2]>0){
    dat[(N[1]+1):(N[1]+N[2]), 1]=1
    dat[(N[1]+1):(N[1]+N[2]), 2]=0
  }
  if(N[3]>0){
    dat[(N[1]+N[2]+1):(N[1]+N[2]+N[3]), 1]=0
    dat[(N[1]+N[2]+1):(N[1]+N[2]+N[3]), 2]=1
  }
  if(N[4]>0){
    dat[(N[1]+N[2]+N[3]+1):(N[1]+N[2]+N[3]+N[4]), ]=0
  }
  tau_hat = Z_all %*% dat[, 1]/(m) - (1 - Z_all) %*% dat[, 2]/(n - m)
  
  pl = sum(round(tau_hat,15)>=round(tau_obs,15))/n_Z_all
  return(pl)
}

pval_two <- function(n, m, N, Z_all, tau_obs){
  n_Z_all = dim(Z_all)[1]
  dat = matrix(NA, nrow=n, ncol=2)
  if(N[1]>0){
    dat[1:N[1],]=1
  }
  if(N[2]>0){
    dat[(N[1]+1):(N[1]+N[2]), 1]=1
    dat[(N[1]+1):(N[1]+N[2]), 2]=0
  }
  if(N[3]>0){
    dat[(N[1]+N[2]+1):(N[1]+N[2]+N[3]), 1]=0
    dat[(N[1]+N[2]+1):(N[1]+N[2]+N[3]), 2]=1
  }
  if(N[4]>0){
    dat[(N[1]+N[2]+N[3]+1):(N[1]+N[2]+N[3]+N[4]), ]=0
  }
  tau_hat = Z_all %*% dat[, 1]/(m) - (1 - Z_all) %*% dat[, 2]/(n - m)
  
  tau_N = (N[2]-N[3])/n 
  pd = sum(round(abs(tau_hat-tau_N),15)>=round(abs(tau_obs-tau_N),15))/n_Z_all
  return(pd)
}

# N11, N10, N01 can be vector
check_compatible <- function(n11, n10, n01, n00, N11, N10, N01){
  n = n11+n10+n01+n00
  n_t = length(N10)
  left = apply(cbind(rep(0,n_t), n11-N10, N11-n01, N11+N01-n10-n01),1,max)
  right = apply(cbind(N11, rep(n11, n_t), N11+N01-n01, n-N10-n01-n10),1,min)
  compat = (left<=right)
  return(compat)
}

tau_lower_N11_oneside <- function(n11, n10, n01, n00, N11, Z_all, alpha){
  n = n11+n10+n01+n00
  m = n11+n10
  N01 = 0
  N10 = 0
  tau_obs = n11/m - n01/(n-m)
  # N01 range from 0 to n-N11
  M = rep(0, (n-N11+1))
  while(N10<=(n-N11-N01) & N01 <= (n-N11)){
    pl = pval_one_lower(n, m, c(N11, N10, N01, n-(N11+N10+N01)), Z_all, tau_obs)
    if(pl>=alpha){
      M[N01+1] = N10
      N01 = N01 + 1
    }else{N10=N10+1}
  }
  if(N01 <= (n-N11) ){
    M[(N01+1):(n-N11+1)] = n+1
  }
  # need to change
  N11_vec0 = rep(N11, (n-N11+1))
  N10_vec0 = M
  N01_vec0 = c(0:(n-N11))
  
  N11_vec = NULL
  N10_vec = NULL
  N01_vec = NULL
  for(i in 1:length(N11_vec0)){
    if(N10_vec0[i]<=(n-N11_vec0[i]-N01_vec0[i])){
      N10_vec = c(N10_vec, c(N10_vec0[i]:(n-N11_vec0[i]-N01_vec0[i])))
      N11_vec = c(N11_vec, rep(N11_vec0[i], (n-N11_vec0[i]-N01_vec0[i]-N10_vec0[i]+1)))
      N01_vec = c(N01_vec, rep(N01_vec0[i], (n-N11_vec0[i]-N01_vec0[i]-N10_vec0[i]+1)))
    }
  }
  
  compat = check_compatible(n11, n10, n01, n00, N11_vec, N10_vec, N01_vec)
  if(sum(compat)>0){
    tau_min = min(N10_vec[compat] - N01_vec[compat])/n
    accept_pos = which(N10_vec[compat]-N01_vec[compat] == n*tau_min)
    accept_pos = accept_pos[1]
    N_accept = c(N11, N10_vec[compat][accept_pos], N01_vec[compat][accept_pos], n-(N11+N10_vec[compat][accept_pos]+N01_vec[compat][accept_pos]))
  }else{
    tau_min = (n11+n00)/n 
    N_accept = NA
  }
  return(list(tau_min=tau_min, N_accept=N_accept))
}

tau_lower_oneside <- function(n11, n10, n01, n00, alpha, nperm){
  n = n11+n10+n01+n00
  m = n11+n10
  if(choose(n,m)<=nperm){
    Z_all = nchoosem(n,m)
  }else{
    Z_all = comb(n, m, nperm)
  }
  tau_min = (n11+n00)/n
  N_accept=NA
  for(N11 in 0:(n11+n01)){
    tau_min_N11 = tau_lower_N11_oneside(n11, n10, n01, n00, N11, Z_all, alpha)
    if(tau_min_N11$tau_min < tau_min){
      N_accept = tau_min_N11$N_accept
    }
    tau_min = min(tau_min, tau_min_N11$tau_min)
  }
  tau_lower = tau_min
  tau_upper = (n11+n00)/n
  return(list(tau_lower = tau_lower, tau_upper = tau_upper, N_accept = N_accept))
}


tau_lower_N11_twoside <- function(n11, n10, n01, n00, N11, Z_all, alpha){
  n = n11+n10+n01+n00
  m = n11+n10
  tau_obs = n11/m - n01/(n-m)
  ntau_obs = n*n11/m - n* n01/(n-m)
  # N01 range from max((-n*tau_obs),0) to n-N11
  N10 = 0
  N01_vec0 = c(0:(n-N11))[c(0:(n-N11))>=(-ntau_obs)]
  N01 = min(N01_vec0)
  M = rep(NA, length(N01_vec0))
  ### need to change
  ### counting number of randomization test
  rand_test_num = 0
  while(N10<=(n-N11-N01) & N01 <= (n-N11)){
    if(N10<=(N01+ntau_obs)){
      pl = pval_two(n, m, c(N11, N10, N01, n-(N11+N10+N01)), Z_all, tau_obs)
      rand_test_num = rand_test_num + 1
      if(pl >= alpha){
        M[N01_vec0==N01] = N10
        N01 = N01 + 1
      }else{N10=N10+1}
    }else{
      M[N01_vec0==N01] = N10
      N01 = N01+1
    }
  }
  if(N01 <= (n-N11) ){
    M[N01_vec0>=N01] = floor(N01_vec0[N01_vec0>=N01]+ntau_obs)+1
  }
  
  N11_vec0 = rep(N11,length(N01_vec0))
  N10_vec0 = M
  
  N11_vec = NULL
  N10_vec = NULL
  N01_vec = NULL
  for(i in 1:length(N11_vec0)){
    N10_upper = min((n-N11_vec0[i]-N01_vec0[i]), floor(N01_vec0[i]+ntau_obs))
    if(N10_vec0[i]<=N10_upper){
      N10_vec = c(N10_vec, c(N10_vec0[i]:N10_upper))
      N11_vec = c(N11_vec, rep(N11_vec0[i], (N10_upper-N10_vec0[i]+1)))
      N01_vec = c(N01_vec, rep(N01_vec0[i], (N10_upper-N10_vec0[i]+1)))
    }
  }
  
  compat = check_compatible(n11, n10, n01, n00, N11_vec, N10_vec, N01_vec)
  if(sum(compat)>0){
    tau_min = min(N10_vec[compat] - N01_vec[compat])/n
    accept_pos = which(N10_vec[compat]-N01_vec[compat] == n*tau_min)
    accept_pos = accept_pos[1]
    N_accept_min = c(N11, N10_vec[compat][accept_pos], N01_vec[compat][accept_pos], n-(N11+N10_vec[compat][accept_pos]+N01_vec[compat][accept_pos]))
    
    tau_max = max(N10_vec[compat] - N01_vec[compat])/n
    accept_pos = which(N10_vec[compat]-N01_vec[compat] == n*tau_max)
    accept_pos = accept_pos[1]
    N_accept_max = c(N11, N10_vec[compat][accept_pos], N01_vec[compat][accept_pos], n-(N11+N10_vec[compat][accept_pos]+N01_vec[compat][accept_pos]))
    
    
  }else{
    tau_min = Inf
    N_accept_min = NA
    tau_max = -Inf
    N_accept_max = NA
  }
  return(list(tau_min=tau_min, tau_max=tau_max, N_accept_min=N_accept_min, N_accept_max=N_accept_max, rand_test_num = rand_test_num))
}


tau_twoside_lower <- function(n11, n10, n01, n00, alpha, Z_all){
  n = n11+n10+n01+n00
  m = n11+n10
  #if(choose(n,m)<=nperm){
  #  Z_all = nchoosem(n,m)
  #}else{
  #  Z_all = comb(n, m, nperm)
  #}
  tau_obs = n11/m - n01/(n-m)
  ntau_obs = n*n11/m - n* n01/(n-m)
  tau_min = Inf
  tau_max = -Inf
  N_accept_min = NA
  N_accept_max = NA
  ### counting number of randomization test
  rand_test_total = 0
  
  for(N11 in 0:min((n11+n01), n+ntau_obs)){
    tau_min_N11 = tau_lower_N11_twoside(n11, n10, n01, n00, N11, Z_all, alpha)
    rand_test_total = rand_test_total + tau_min_N11$rand_test_num
    if(tau_min_N11$tau_min < tau_min){
      N_accept_min = tau_min_N11$N_accept_min
    }
    if(tau_min_N11$tau_max > tau_max){
      N_accept_max = tau_min_N11$N_accept_max
    }
    tau_min = min(tau_min, tau_min_N11$tau_min)
    tau_max = max(tau_max, tau_min_N11$tau_max)
  }
  tau_lower = tau_min
  tau_upper = tau_max
  N_accept_lower = N_accept_min
  N_accept_upper = N_accept_max
  return(list(tau_lower = tau_lower, N_accept_lower= N_accept_lower, 
              tau_upper = tau_upper, N_accept_upper = N_accept_upper,
              rand_test_total=rand_test_total))
}


tau_twoside_less_treated <- function(n11, n10, n01, n00, alpha, nperm){
  n = n11+n10+n01+n00
  m = n11+n10
  if(choose(n,m)<=nperm){
    Z_all = nchoosem(n,m)
  }else{
    Z_all = comb(n, m, nperm)
  }
  ci_lower = tau_twoside_lower(n11, n10, n01, n00, alpha, Z_all)
  ci_upper = tau_twoside_lower(n10, n11, n00, n01, alpha, Z_all)
  rand_test_total = ci_lower$rand_test_total + ci_upper$rand_test_total
  
  
  tau_lower = min(ci_lower$tau_lower, -1*ci_upper$tau_upper)
  tau_upper = max(ci_lower$tau_upper, -1*ci_upper$tau_lower)
  
  
  if(tau_lower == ci_lower$tau_lower){
    N_accept_lower = ci_lower$N_accept_lower
  }else{
    N_accept_lower = ci_upper$N_accept_upper[c(4,3,2,1)]
  }
  
  if(tau_upper == -1*ci_upper$tau_lower){
    N_accept_upper = ci_upper$N_accept_lower[c(4,3,2,1)]
  }else{
    N_accept_upper = ci_lower$N_accept_upper
  }
 
  return(list(tau_lower=tau_lower, tau_upper = tau_upper,  N_accept_lower= N_accept_lower, N_accept_upper=N_accept_upper, rand_test_total=rand_test_total))
}

tau_twoside <- function(n11, n10, n01, n00, alpha, nperm){
  n = n11+n10+n01+n00
  m = n11+n10
  if(m>(n/2)){
    ci = tau_twoside_less_treated(n01, n00, n11, n10, alpha, nperm)
    tau_lower = -ci$tau_upper 
    tau_upper = -ci$tau_lower
    N_accept_lower = ci$N_accept_lower[c(1,3,2,4)]
    N_accept_upper = ci$N_accept_upper[c(1,3,2,4)]
    rand_test_total = ci$rand_test_total
  }else{
    ci = tau_twoside_less_treated(n11, n10, n01, n00, alpha, nperm)
    tau_lower = ci$tau_lower 
    tau_upper = ci$tau_upper  
    N_accept_lower = ci$N_accept_lower 
    N_accept_upper = ci$N_accept_upper
    rand_test_total = ci$rand_test_total
  }
  return(list(tau_lower=tau_lower, tau_upper = tau_upper,  N_accept_lower= N_accept_lower, N_accept_upper=N_accept_upper, rand_test_total=rand_test_total))
  
}



#######
exact_CI_odd <- function(N,n,x,alpha){
  #N=10
  #alpha=0.1
  #n=5     
  # n must be an odd number
  
  # indicator fucntion of interval [a,b]
  ind<- function(x,a,b){
    (x>=a)*(x<=b)
  }
  
  lci<- function(x,n,alpha){   # the lower limit of 1-alpha CP interval
    kk=1:length(x)
    for (i in kk){
      if (x[i]<0.5){kk[i]=0} else {aa=0:N
                                   bb=aa+1
                                   bb[2:(N+1)]=phyper(x[i]-1,aa[2:(N+1)]-1,N-aa[2:(N+1)]+1,n)
                                   dd=cbind(aa,bb)
                                   dd=dd[which(dd[,2]>=1-alpha),]
                                   if (length(dd)==2){kk[i]=dd[1]} else {kk[i]=max(dd[,1])}
      }}
    kk
  }
  
  uci<- function(x,n,alpha){ # upper limit of 1-alpha CP interval
    N-lci(n-x,n,alpha)
  }
  
  xx=0:n
  lcin1=lci(xx,n,alpha/2)
  ucin1=uci(xx,n,alpha/2)   #two-sided 1-alpha interval
  lcin2=lci(xx,n,alpha)     
  ucin2=uci(xx,n,alpha)   #two-sided 1-2alpha interval
  
  lciw=lcin1  #  lcin1<=lciw<=lcin2
  uciw=ucin1  #  ucin2<=uciw<=ucin1
  
  # for an odd number n 
  
  xvalue=floor(n/2)+1  # xvalue >=1
  while (xvalue>0.5){  ##
    al=lcin2[xvalue]-lciw[xvalue]+1
    au=uciw[xvalue]-ucin2[xvalue]+1
    
    if (al*au>1){ ### 
      
      ff<-array(,dim=c(al*au,4)) #ff contains low, up, up-low, and min(coverage) 
      for(i in 1:al)
      {
        ff[((i-1)*au+1):(i*au),1]=lciw[xvalue]+i-1
        ff[((i-1)*au+1):(i*au),2]=(ucin2[xvalue]):(uciw[xvalue])
        ff[((i-1)*au+1):(i*au),3]=ff[((i-1)*au+1):(i*au),2]-ff[((i-1)*au+1):(i*au),1]
      }
      
      for (ii in 1:dim(ff)[1]){ #ii
        #for (ii in 1:1){ #ii
        
        lciw[xvalue]=ff[ii,1]
        uciw[xvalue]=ff[ii,2]
        lciw[n+2-xvalue]=N-uciw[xvalue]
        uciw[n+2-xvalue]=N-lciw[xvalue]
        
        # the coverage probability function for the combined interval. 
        cpci<- function(M){
          kk=1:length(M)
          for (i in kk){
            xx<- 0:n
            indp=xx
            uu=0 
            while (uu<n+0.5) {
              indp[uu+1]=ind(M[i],lciw[uu+1],uciw[uu+1])*dhyper(uu,M[i],N-M[i],n)
              uu=uu+1}
            kk[i]=sum(indp)
          }
          kk
        }
        M=0:N
        ff[ii,4]=min(cpci(M))
        
      } #ii
      
      ff=ff[which(ff[,4]>=1-alpha),]
      if (length(ff)>4){
        ff=ff[order(ff[,3]),]
        lciw[xvalue]=ff[1,1]
        uciw[xvalue]=ff[1,2]
      } else {lciw[xvalue]=ff[1]
              uciw[xvalue]=ff[2]}
      lciw[n+2-xvalue]=N-uciw[xvalue]
      uciw[n+2-xvalue]=N-lciw[xvalue]
    } ###
    xvalue=xvalue-1
  }  ##
  result=cbind(xx,lciw,uciw,lcin1,ucin1,lciw-lcin1,ucin1-uciw)  # the improved and original intervals
  
  
  # the coverage probability function for the combined interval. 
  cpcig<- function(M,lcin,ucin){
    kk=1:length(M)
    for (i in kk){
      xx<- 0:n
      indp=xx
      uu=0 
      while (uu<n+0.5) {
        indp[uu+1]=ind(M[i],lcin[uu+1],ucin[uu+1])*dhyper(uu,M[i],N-M[i],n)
        uu=uu+1}
      kk[i]=sum(indp)
    }
    kk
  }
  
  # cpwang=cpcig(M,lciw,uciw)
  # cptwo=cpcig(M,lcin1,ucin1)
  # cbind(M,cpwang,cptwo,cpwang-cptwo)
  # min(cpwang)
  # min(cptwo)
  result
  lower = result[xx==x,2]
  upper = result[xx==x,3]
  return(list(lower=lower, upper=upper))
}

######
exact_CI_even <- function(N,n,x,alpha){
  # indicator fucntion of interval [a,b]
  ind<- function(x,a,b){
    (x>=a)*(x<=b)
  }
  
  lci<- function(x,n,alpha){   # the lower limit of 1-alpha CP interval
    kk=1:length(x)
    for (i in kk){
      if (x[i]<0.5){kk[i]=0} else {aa=0:N
                                   bb=aa+1
                                   bb[2:(N+1)]=phyper(x[i]-1,aa[2:(N+1)]-1,N-aa[2:(N+1)]+1,n)
                                   dd=cbind(aa,bb)
                                   dd=dd[which(dd[,2]>=1-alpha),]
                                   if (length(dd)==2){kk[i]=dd[1]} else {kk[i]=max(dd[,1])}
      }}
    kk
  }
  
  uci<- function(x,n,alpha){ # upper limit of 1-alpha CP interval
    N-lci(n-x,n,alpha)
  }
  
  xx=0:n
  lcin1=lci(xx,n,alpha/2)
  ucin1=uci(xx,n,alpha/2)   #two-sided 1-alpha interval
  lcin2=lci(xx,n,alpha)     
  ucin2=uci(xx,n,alpha)   #two-sided 1-2alpha interval
  
  lciw=lcin1  #  lcin1<=lciw<=lcin2
  uciw=ucin1  #  ucin2<=uciw<=ucin1
  
  # for an even number n 
  
  xvalue=n/2+1  # start from the center
  aa=lciw[xvalue]:floor(N/2)
  
  
  ii=1
  while (ii <length(aa)+0.5){ #ii
    lciw[xvalue]=aa[ii]
    uciw[xvalue]=N-aa[ii]
    
    # the coverage probability function for the combined interval. 
    cpci<- function(M){
      kk=1:length(M)
      for (i in kk){
        xx<- 0:n
        indp=xx
        uu=0 
        while (uu<n+0.5) {
          indp[uu+1]=ind(M[i],lciw[uu+1],uciw[uu+1])*dhyper(uu,M[i],N-M[i],n)
          uu=uu+1}
        kk[i]=sum(indp)
      }
      kk
    }
    M=0:N
    bb=min(cpci(M))
    if (bb>=1-alpha){ii1=ii
                     ii=ii+1} else {ii=length(aa)+1}
  } #ii
  lciw[xvalue]=aa[ii1]
  uciw[xvalue]=N-lciw[xvalue]
  
  
  xvalue=n/2  # xvalue >=1
  while (xvalue>0.5){  ##
    al=lcin2[xvalue]-lciw[xvalue]+1
    au=uciw[xvalue]-ucin2[xvalue]+1
    
    if (al*au>1){ ### 
      
      ff<-array(,dim=c(al*au,4))
      for(i in 1:al)
      {
        ff[((i-1)*au+1):(i*au),1]=lciw[xvalue]+i-1
        ff[((i-1)*au+1):(i*au),2]=(ucin2[xvalue]):(uciw[xvalue])
        ff[((i-1)*au+1):(i*au),3]=ff[((i-1)*au+1):(i*au),2]-ff[((i-1)*au+1):(i*au),1]
      }
      
      for (ii in 1:dim(ff)[1]){ #ii
        #for (ii in 1:1){ #ii
        
        lciw[xvalue]=ff[ii,1]
        uciw[xvalue]=ff[ii,2]
        lciw[n+2-xvalue]=N-uciw[xvalue]
        uciw[n+2-xvalue]=N-lciw[xvalue]
        
        # the coverage probability function for the combined interval. 
        cpci<- function(M){
          kk=1:length(M)
          for (i in kk){
            xx<- 0:n
            indp=xx
            uu=0 
            while (uu<n+0.5) {
              indp[uu+1]=ind(M[i],lciw[uu+1],uciw[uu+1])*dhyper(uu,M[i],N-M[i],n)
              uu=uu+1}
            kk[i]=sum(indp)
          }
          kk
        }
        M=0:N
        ff[ii,4]=min(cpci(M))
        
      } #ii
      
      ff=ff[which(ff[,4]>=1-alpha),]
      if (length(ff)>4){
        ff=ff[order(ff[,3]),]
        lciw[xvalue]=ff[1,1]
        uciw[xvalue]=ff[1,2]
      } else {lciw[xvalue]=ff[1]
              uciw[xvalue]=ff[2]}
      lciw[n+2-xvalue]=N-uciw[xvalue]
      uciw[n+2-xvalue]=N-lciw[xvalue]
    } ###
    xvalue=xvalue-1
  }  ##
  cbind(xx,lciw,uciw,lcin1,ucin1) # the improved and original intervals
  lower = lciw[xx==x]
  upper = uciw[xx==x]
  return(list(lower=lower, upper=upper))
}


exact_CI <- function(N,n,x,alpha){
  if(n%%2==1){
    ci = exact_CI_odd(N,n,x,alpha)
  }else{
    ci = exact_CI_even(N,n,x,alpha)
  }
  lower = as.numeric(ci$lower)
  upper = as.numeric(ci$upper)
  return(list(lower=lower, upper=upper))
}


combin_exact_CI <- function(n11,n10,n01,n00, alpha){
  n = n11+n10+n01+n00
  m = n11+n10
  ci_1plus = exact_CI(N=n,n=m,x=n11,alpha/2)
  ci_plus1 = exact_CI(N=n,n=(n-m),x=n01,alpha/2)
  upper = (ci_1plus$upper - ci_plus1$lower)/n
  lower = (ci_1plus$lower - ci_plus1$upper)/n
  return(list(tau_lower = lower, tau_upper = upper))
}


N_plus1_exact_CI <- function(n11,n10,n01,n00, alpha){
  n = n11+n10+n01+n00
  m = n11+n10
  tau_min = Inf
  tau_max = -Inf
  ci_plus1 = exact_CI(N=n,n=(n-m),x=n01,alpha)
  for(N_plus1 in ci_plus1$lower:ci_plus1$upper){
    for(N11 in 0 : N_plus1){
      N01 = N_plus1 - N11
      for(N10 in 0:(n-N_plus1)){
        N00 = n-N_plus1 - N10
        if(check_compatible(n11, n10, n01, n00, N11, N10, N01)){
          tau = (N10-N01)/n
          tau_min = min(tau, tau_min)
          tau_max = max(tau, tau_max)
        }
      }
    }
  }
  upper = tau_max
  lower = tau_min
  return(list(tau_lower = lower, tau_upper = upper))
}




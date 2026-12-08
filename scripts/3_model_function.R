#### 4 model config ####
nll <- function(par){
  getAll(par,dat)
  
  ### loading data ####
  if (!exists("rec")) {
    warning("Recruitment assumed flat", call. = FALSE)
    rec <- 0
  }else if (rec==1) {
    warning("Recruitment assumed Beverton-Holt", call. = FALSE)
  } else if (rec==2) {
    warning("Recruitment assumed Ricker", call. = FALSE)
  }
  if (selex=="logistic") {
    warning("Selectivity set as logistic", call. = FALSE)
  }else if (selex=="dome") {
    warning("Selectivity set as dome-shaped", call. = FALSE)
  } else if (selex!="logistic"&selex!="dome") {
    warning("Selectivity not specified (or invalid). Assuming 'logistic'.", call. = FALSE)
  }
  R0 <- exp(logR0)
  q <- exp(logq)
  Fi <- exp(logF)
  sigmaIdx <- exp(logSigmaIdx)
  sigmaRec <- exp(logSigmaR)
  sigmaC <- exp(logSigmaC)
  sigmaF <- exp(logSigmaF)
  SL50 <- exp(logSL50)
  SL95 <- SL50 + exp(logdiff)
  theta=exp(logTheta)
  if(!exists("fixedPars")) fixedPars <- character(0)
  
  ### length, weigth and selex per age ####
  La <- linf*(1-exp(-k*(ages-t0)))
  Wa <- aw*La^bw/1e6
  
  if(selex=="dome"){
    desWid <- exp(log.desc)
    kc <- log(0.95)/log(0.5)
    peak <- (SL95-(sqrt(kc)*SL50))/(1-sqrt(kc))
    ascWid <- (peak-SL50)/(sqrt((-2*log(0.5))))
    wt <- plogis(20*(La-peak)/(1+abs(La-peak)))
    Sa <- (1-wt)*exp(-0.5*((La-peak)/ascWid)^2)+wt*exp(-0.5*((La-peak)/desWid)^2)
  }else{
    desWid <- 1e4
    kc <- log(0.95)/log(0.5)
    peak <- (SL95-(sqrt(kc)*SL50))/(1-sqrt(kc))
    ascWid <- (peak-SL50)/(sqrt((-2*log(0.5))))
    wt <- plogis(20*(La-peak)/(1+abs(La-peak)))
    Sa <- (1-wt)*exp(-0.5*((La-peak)/ascWid)^2)+wt*exp(-0.5*((La-peak)/desWid)^2)
  }
  
  Mata=1/(1+exp(-log(19)*(La-L50)/(L95-L50)))
  
  ### Mortality matrixes ####
  Fmat <- outer(Sa,Fi)
  Zmat <- Fmat+M
  
  ### ssb virgin ####
  SSBv <- c(R0,rep(0,length(ages)-1))
  for (a in 1:(Amax-1)) {
    SSBv[a+1] <- SSBv[a]*exp(-M)
  }
  SSBv[Amax] <- SSBv[Amax-1]*exp(-M)/(1-exp(-M))
  SSB0 <- sum(SSBv*Wa*Mata*0.5)
  
  ### biomass matrix ####
  N <- matrix(0,nrow = Amax,ncol = length(years))
  
  ### recruitment  ####
  if(rec==0){ # flat
    N[1,1] <- R0*exp(RecDevs[1] - 0.5*sigmaRec^2)
    for (t in 2:length(N[1,])) {
      N[1,t] <- R0*exp(RecDevs[t]-(0.5*sigmaRec^2))
    }
    
    for (a in 1:(Amax-1)) {
      N[a+1,1] <- R0*exp(RecDevs[1] - 0.5*sigmaRec^2)*exp(-M*a)
    }
    N[Amax,1] <- N[Amax-1,1]*exp(-M)/(1-exp(-M))
    
    for (t in 1:(length(years)-1)) {
      for (a in 1:(Amax-1)) {
        N[a+1,t+1] <- N[a,t]*exp(-Zmat[a,t])
      }
      N[Amax,t+1] <- N[Amax-1,t]*exp(-Zmat[Amax-1,t]) + N[Amax, t] * exp(-Zmat[Amax, t])
    }
  } else if(rec==1){ # Beverton and Holt
    
    N[1,1] <- R0*exp(RecDevs[1] - 0.5*sigmaRec^2)
    for (a in 1:(Amax-1)) {
      N[a+1,1] <- R0*exp(RecDevs[1] - 0.5*sigmaRec^2)*exp(-M*a)
    }
    N[Amax,1] <- N[Amax-1,1]*exp(-M)/(1-exp(-M))
    
    for (t in 1:(length(years)-1)) {
      ssbly <- sum(N[,t]*Wa*Mata*0.5)
      N[1,t+1] <- (4*h*R0*ssbly)/(SSB0*(1-h)+ssbly*(5*h-1))*exp(RecDevs[t+1] - 0.5*sigmaRec^2)
      
      for (a in 1:(Amax-1)) {
        N[a+1,t+1] <- N[a,t]*exp(-Zmat[a,t])
      }
      N[Amax, t+1] <- N[Amax-1, t] * exp(-Zmat[Amax-1, t]) + N[Amax, t] * exp(-Zmat[Amax, t])
    }
    
  } else if(rec==2){ # Ricker's 
    N[1,1] <- R0*exp(RecDevs[1] - 0.5*sigmaRec^2)
    for (a in 1:(Amax-1)) {
      N[a+1,1] <- R0*exp(RecDevs[1] - 0.5*sigmaRec^2)*exp(-M*a)
    }
    N[Amax,1] <- N[Amax-1,1]*exp(-M)/(1-exp(-M))
    
    for (t in 1:(length(years)-1)) {
      ssbly <- sum(N[,t]*Wa*Mata*0.5)
      N[1,t+1] <- R0*(ssbly/SSB0)*exp((log(5*h)/0.8)*(1-ssbly/SSB0))* exp(RecDevs[t+1] - 0.5*sigmaRec^2)
      
      for (a in 1:(Amax-1)) {
        N[a+1,t+1] <- N[a,t]*exp(-Zmat[a,t])
      }
      N[Amax, t+1] <- N[Amax-1, t] * exp(-Zmat[Amax-1, t]) + N[Amax, t] * exp(-Zmat[Amax, t])
    }
  }
  
  ### nll RecDevs ####
  nll.recdevs.i <- -(dnorm(RecDevs,0,sigmaRec,log=TRUE)) #################
  nll.recdevs <- sum(nll.recdevs.i)
  
  ### predicted catch ####
  logPredC <- log(colSums(Fmat/Zmat*(1-exp(-Fmat-M))*N*Wa))
  
  ### nll catch ####
  nll.catch.i <- -(dnorm(log(catch), logPredC, sigmaC, log=TRUE))
  nll.catch <- sum(nll.catch.i)
  
  ### abundance index ####
  Ba <- N*Wa*Sa
  IndexPred <- colSums(q*Ba)
  IndexPred <- IndexPred[index.idx]
  ### nll index ####
  nll.index.i <- -(dnorm(log(index.obs), log(IndexPred), sigmaIdx, log=TRUE))
  nll.index <- sum(nll.index.i)
  
  ### lengths ####
  low <- c(-Inf,rep(0,length(length.bins)-1))
  for (i in 2:length(length.bins)) {
    low[i] <- length.bins[i]-0.5
  }
  
  upp <- c(rep(0,length(length.bins)-1), Inf)
  for (i in 1:(length(length.bins)-1)) {
    upp[i] <- length.bins[i]+0.5
  }
  
  Lmat <- matrix(0,nrow=length(ages), ncol=length(length.bins))
  for (t in 1:length(length.bins)) {
    for (a in 1:Amax) {
      Lmat[a,t] <-  pnorm((upp[t]),La[a],CV_len*La[a]) - pnorm((low[t]),La[a],CV_len*La[a])
    }
  }
  
  Lmat <- Lmat/rowSums(Lmat)
  
  Cnum <- (Fmat/Zmat)*(1-exp(-Zmat))*N
  Pmat <- matrix(0,nrow=length(years), ncol=length(length.bins))
  for (t in 1:length(years)) {
    Lvul <- colSums(Cnum[,t]*Lmat)
    Lvul <- Lvul/sum(Lvul) ###+0.00001
    Pmat[t,] <- Lvul
  }
  
  Pmat <- Pmat[length.idx,]
  
  nll.length.i <- rep(0,nrow(Pmat))
  n.fish <- rowSums(length.obs)
  ### nll lengths ####
  if(ESS==FALSE){
    for (i in 1:length(nll.length.i)) {
      nll.length.i[i] <- -sum(dmultinom(x=as.vector(length.obs[i,]), prob=Pmat[i,], log=TRUE))
    }
    nll.length <- sum(nll.length.i)
  } else {
    for (i in 1:length(nll.length.i)) {
      phat.i <- (as.vector(Pmat[i,]) + 1e-10) / sum(as.vector(Pmat[i,]) + 1e-10)
      alpha <- theta*n.fish[i]*phat.i
      nll.length.i[i] <- -sum(RTMBdist::ddirmult(x=as.vector(length.obs[i,]),
                                                 size=n.fish[i],alpha = alpha, log=TRUE))
      
    }
    length.ESS <- (1+theta*n.fish)/(1+theta)
    nll.length <- sum(nll.length.i)
  }
  ### nll F (Random Walk) ####
  nll.rwF <- -sum(dnorm(diff(logF), 0, sigmaF, log=TRUE))
  
  ### nll total ####
  ret <- sum(nll.recdevs,nll.catch,nll.index,nll.length, nll.rwF
  )
  
  ### reports ####
  Rec<- N[1, ]
  Bvul <- colSums(Ba)
  SSB <- colSums(N*Wa*Mata*0.5)
  B<- colSums(N*Wa)
  F <- apply(Fmat, 2, max) ########
  Bratio <- SSB/SSB0
  SLdiff <- SL95-SL50
  E <- exp(logPredC)/B
  
  # pred values
  ADREPORT(Pmat)
  ADREPORT(q)
  ADREPORT(logPredC)
  ADREPORT(IndexPred)
  if(!"logSigmaIdx" %in% fixedPars) ADREPORT(sigmaIdx)
  if(!"logSigmaC" %in% fixedPars) ADREPORT(sigmaC)
  if(!"logSigmaR" %in% fixedPars) ADREPORT(sigmaRec)
  if(!"logSigmaF" %in% fixedPars) ADREPORT(sigmaF)
  # Dirichlet weighting
  if(ESS){
    ADREPORT(length.ESS)
    ADREPORT(theta)
  }
  
  # nll components
  ADREPORT(ret)
  ADREPORT(nll.recdevs)
  ADREPORT(nll.catch)
  ADREPORT(nll.index)
  ADREPORT(nll.length)
  ADREPORT(nll.rwF)
  ADREPORT(nll.catch.i)
  ADREPORT(nll.index.i)
  ADREPORT(nll.length.i)
  
  # biology
  ADREPORT(Wa)
  ADREPORT(Mata)
  if(!"M" %in% fixedPars) ADREPORT(M)
  if(!"h" %in% fixedPars) ADREPORT(h)
  
  # stock status
  ADREPORT(SSB0)
  ADREPORT(R0)
  ADREPORT(SSB)
  ADREPORT(B)
  ADREPORT(Bvul)
  ADREPORT(E)
  ADREPORT(SL50)
  ADREPORT(SL95)
  ADREPORT(SLdiff)
  ADREPORT(peak)
  ADREPORT(ascWid)
  ADREPORT(wt)
  ADREPORT(Sa)
  ADREPORT(Rec)
  ADREPORT(Bratio)
  ADREPORT(F)
  #####  
  return(ret)
}

##
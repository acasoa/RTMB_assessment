#### 0 load packages ####
library(RTMB)
library(SPoRC)
library(scales)
library(dplyr)
library(parallel)
#### 1 data preparation ####

cat <- read.csv(paste0("data/",sp,".sc1.csv"))
ind <- read.csv(paste0("data/",sp,".index.csv"))
{len <- read.csv(paste0("data/",sp,".LenComp.csv"), header = FALSE)
colnames(len) <- as.character(len[1,])
len <- len[-1,]}
input <- read.csv(paste0("data/",sp,"_LH.csv"))

dat <- list(
  years=as.vector(cat$Year),
  catch=as.vector(cat$Handline),
  index.obs=as.vector(ind$Index),
  index.yrs=as.vector(ind$Year),
  index.idx=as.vector(match(ind$Year, cat$Year)),
  length.obs=as.matrix((as.matrix(len[, 6:ncol(len)]))),
  length.yrs=as.vector(as.numeric(len$Year)),
  length.idx=as.vector(match(len$Year,cat$Year)),
  length.nsamps=as.vector(as.numeric(len$Nsamps)),
  length.bins=as.vector(as.numeric(colnames(len)[6:ncol(len)])),
  linf=input$Linf,
  k=input$k,
  t0=input$t0,
  aw=input$aw,
  bw=input$bw,
  Amax=input$Amax,
  ages=as.vector(1:input$Amax),
  L50=input$L50,
  L95=input$L95,
  rec=input$rec,
  ESS=input$ESS,
  n_fish_fleets=input$fleets,
  selex=input$selex,
  fixed.pars = c("M","h","logSigmaF","logSigmaR","logSigmaC","logSigmaIdx")
)

par <- list(
  logR0=log(input$R0),
  logq=log(input$q),
  logF=rep(log(input$F),length(as.vector(cat$Year))),
  logSigmaIdx=log(input$SigmaIdx),
  logSigmaR=log(input$SigmaR),
  logSigmaC=log(input$SigmaC),
  RecDevs=rep(0,length(as.vector(cat$Year))-1),
  logSL50=log(input$SL50),
  logdiff=log(diff(c(input$SL50, input$SL95))),
  h=input$h,
  M=input$M,
  log.desc= log(input$desc),
  logSigmaF=log(input$SigmaF),
  logTheta=input$logTheta,
  CV_len = input$CV_len
)

stk <- paste0(sp) ##### name of stock

outputs <- paste0(getwd(),"/outputs/")
outdir <- paste0(outputs,stk)
dir.create(outputs)
dir.create(outdir)

  ### loading data ####
  if (dat$rec==0) {
    warning("Recruitment assumed flat", call. = FALSE)
  }else if (dat$rec==1) {
    warning("Recruitment assumed Beverton-Holt", call. = FALSE)
  } else if (dat$rec==2) {
    warning("Recruitment assumed Ricker", call. = FALSE)
  }
  if (dat$selex=="logistic") {
    warning("Selectivity set as logistic", call. = FALSE)
  }else if (dat$selex=="dome") {
    warning("Selectivity set as dome-shaped", call. = FALSE)
  } else if (dat$selex!="logistic"&dat$selex!="dome") {
    warning("Selectivity not specified (or invalid). Assuming 'logistic'.", call. = FALSE)
    dat$selex <- "logistic"
  }
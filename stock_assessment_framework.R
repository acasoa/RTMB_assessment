#rm(list = ls())
#graphics.off()
#setwd("E:/Onedrive/Portfolio/Portfolio")
#setwd("C:/Users/Andrey.Soares/Documents/RTMB_assessment")
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
### loading stock data and functions #### 
sps <- c("Lutjanus_analis","Lutjanus_jocu","Lutjanus_synagris","Ocyurus_chrysurus")
for(i in 1:length(sps)){
stts<-Sys.time()
sp <- sps[i]
{## load: 1-data; 2- auxiliary functions; 3-model function
source("scripts/1_load.R"); source("scripts/2_aux_functions.R");source("scripts/3_model_function.R")
}
### model fitting ####
## fixed parameters
mapping <- list(
  M=factor(NA),
  CV_len=factor(NA),
  h=factor(NA),
  logSigmaF=factor(NA),
  logSigmaR=factor(NA),
  logSigmaC=factor(NA),
  logSigmaIdx=factor(NA),
  RecDevs=factor(c(NA, seq(2:length(par$RecDevs)))))
  
if(dat$selex=="logistic"){
  mapping$log.desc <- factor(NA)
  }

# random effects
random <- "RecDevs"

obj <- MakeADFun(nll,par, random = random, map = mapping, silent = TRUE)
fit.time <- system.time({fit <- nlminb(obj$par,obj$fn,obj$gr,control = list(iter.max = 2000, eval.max = 4000))})

fit.time
if(max(abs(obj$gr(fit$par)))>1e-4){
  fit <- nlminb(fit$par, obj$fn, obj$gr,control = list(iter.max = 2000, eval.max = 4000,rel.tol = 1e-12))
  }

obj$fn(fit$par)
system.time({sdrep <- sdreport(obj, silent = F)})

pl <- as.list(sdrep, "Est"); plr <- as.list(sdrep, "Est", report=TRUE);plr_se <- as.list(sdrep, "Std. Error", report = TRUE)

BH_RP <- Get_Reference_Points1(data = dat,rep = plr,SPR_x = 0.4, M = par$M, h_trans = par$h)
SPR_RP <- Get_Reference_Points1(data = dat,rep = plr,SPR_x = 0.4, M = par$M, h_trans = par$h, what = "SPR")

fit$par
plr$SLdiff
plr$Bratio
plr$F

fit$convergence
max(abs(obj$gr(fit$par)))
sdrep$pdHess

saveRDS(list(BH_RP = BH_RP, SPR_RP = SPR_RP, fit=fit$par, 
             plr= plr[c("SSB", "Rec", "B", "F", "Bratio", "SSB0", "R0")],
             plr_se= plr_se[c("SSB", "Rec", "B", "F", "Bratio", "SSB0", "R0")]), paste0(outdir,"/outputs.rds"))

saveRDS(list(dat = dat,par_template = par,mapping = mapping,random = random,fit = fit,fit_par = fit$par,
             diagnostics = list(objective = obj$fn(fit$par),max_gradient = max(abs(obj$gr(fit$par))),
                                pdHess = sdrep$pdHess,convergence = fit$convergence,message = fit$message),runtime = fit.time),
        file.path(outdir, "fit_state.rds"))


### diags and plots ####
### parameters for diagnostic analysis ####
do_par <- TRUE
if(do_par==TRUE) n_cores <- 12

#jitter params
sd <- 0.20; n_jitter <- 50; pars <- obj$env$parList(fit$par); seed=123
# retrospective
n_retro <- 5
source("scripts/4_diags.R")
source("scripts/5_plots.R")
ents<-Sys.time()
print(stts-ents)
gc()
}

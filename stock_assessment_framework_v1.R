#### 0 load packages ####
stTime <- Sys.time()
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
library(RTMB)
library(SPoRC)
library(scales)
library(dplyr)
library(parallel)
#### 1 data preparation ####

sp <- "Ocyurus_chrysurus"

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
  rec=1,
  ESS=TRUE,
  n_fish_fleets=1,
  selex="logistic", #or "dome".
  fixed.pars = c("M","h","logSigmaF","logSigmaR","logSigmaC","logSigmaIdx")
)

par <- list(
  logR0=log(input$R0),
  logq=log(input$q),
  logF=rep(log(input$F),length(as.vector(cat$Year))),
  logSigmaIdx=log(input$SigmaIdx),
  logSigmaR=log(input$SigmaR),
  logSigmaC=log(input$SigmaC),
  RecDevs=rep(0,length(as.vector(cat$Year))),
  logSL50=log(input$SL50),
  logdiff=log(diff(c(input$SL50, input$SL95))),
  h=input$h,
  M=input$M,
  log.desc= log(input$desc),
  logSigmaF=log(input$SigmaF),
  logTheta=input$theta,
  CV_len = input$CV_len
)

stk <- paste0(sp) ##### name of stock

outputs <- paste0(getwd(),"/outputs/")
outdir <- paste0(outputs,stk)
dir.create(outputs)
dir.create(outdir)

#### 2 exploratory analysis ####
{
  wd <- 3000
  ht <- 3000
  re <- 300
  png(paste0(outdir,"/input_data.png"), width = wd, height = ht, res = re)
  par(mfrow = c(3, 1), mar = c(4, 4, 2, 1))
  #catches
  plot(dat$years, dat$catch, type="o", xlab="Year", ylab="Catch (t)", main=paste0(stk," catches"), pch=20, lwd=1)
  polygon(x = c(dat$years[1], dat$years, dat$years[length(dat$years)]),y=c(0, dat$catch, 0),
            col = adjustcolor("gray", alpha.f = 0.3),border = NA)
  
  #lengths
  plot(as.numeric(colnames(dat$length.obs)), colSums(dat$length.obs)/sum(colSums(dat$length.obs)),
       type = "l",lwd = 2,xlab = "Length (cm)",ylab = "Proportion",main = paste0(stk," length composition"))
  polygon(c(as.numeric(colnames(dat$length.obs))[1], as.numeric(colnames(dat$length.obs)), 
            as.numeric(colnames(dat$length.obs))[length(as.numeric(colnames(dat$length.obs)))]),
          c(0, colSums(dat$length.obs)/sum(colSums(dat$length.obs)), 0),col = adjustcolor("gray", alpha.f = 0.3),border = NA)
  #index
  plot(dat$index.yrs, dat$index.obs, type="p", xlab="Year", ylab="Index", main=paste0(stk," index"), pch=20, lwd=1)
  polygon(x = c(dat$index.yrs[1], dat$index.yrs, dat$index.yrs[length(dat$index.yrs)]),y=c(0, dat$index.obs, 0),
          col = adjustcolor("gray", alpha.f = 0.3),border = NA)
  i <- which(diff(dat$index.yrs) == 1)
segments(dat$index.yrs[i],     dat$index.obs[i],
         dat$index.yrs[i + 1], dat$index.obs[i + 1])
  graphics.off()
  
  png(paste0(outdir,"/lencomps.png"), width = wd, height = ht, res = re)
  par(mfrow = c(ceiling(sqrt(length(dat$length.yrs))), ceiling(sqrt(length(dat$length.yrs)))))
  for(i in seq_along(dat$length.yrs)) {
    plot(dat$length.obs[i, ],names.arg = as.numeric(colnames(dat$length.obs)),col = "grey70",
         border = "white",main = dat$length.yrs[i],xlab = "Length (cm)",ylab = "Frequency",cex.names = 0.6,
         cex.axis = 0.7,las = 2, type = "l", lwd=2, bty="n")
    
}
graphics.off()
}
#### 3 adapted functions from SPoRC ####
## RPS
Get_Reference_Points1 <- function (data, rep, SPR_x = NULL, t_spwn = 0,sex_ratio_f = 0.5, calc_rec_st_yr = 1, 
                                   rec_age = 1, type = "single_region", what="BH_MSY", n_avg_yrs = 1, 
                                   local_bh_msy_newton_steps = 6, M=NULL, h_trans=NULL) 
{
  f_ref_pt <- vector()
  b_ref_pt <- vector()
  virgin_b_ref_pt <- vector()
  n_yrs <- length(data$years)
  avg_yrs <- (n_yrs - n_avg_yrs + 1):n_yrs
  if (type == "single_region") {
    if (!what %in% c("SPR", "BH_MSY")) 
      stop("what is not correctly specified! Should be SPR, BH_MSY for type = single_region")
    data_list <- list()
    n_ages <- length(data$ages)
    n_years <- length(data$years)
    data_list$t_spwn <- t_spwn
    data_list$F_fract_flt <- 1
    fish_sel_avg <- rep$Sa
    data_list$fish_sel <- array(fish_sel_avg, dim = c(n_ages, 
                                                      data$n_fish_fleets))
    natmort_avg <- data_list$natmort <- as.vector(M)
    data_list$WAA <- rep$Wa
    data_list$MatAA <- rep$Mata
    data_list$sex_ratio_f <- sex_ratio_f
    
    single_region_SPR1 <- function (par_list){
      
      "c" <- RTMB::ADoverload("c")
      "[<-" <- RTMB::ADoverload("[<-")
      RTMB::getAll(par_list, data_list)
      n_ages = dim(fish_sel)[1]
      F_x = exp(log_F_x)
      SB_age = Nspr = array(0, dim = c(2, n_ages))
      Nspr[, 1] = 1 * sex_ratio_f
      for (j in 2:(n_ages - 1)) {
        Nspr[1, j] = Nspr[1, j - 1] * exp(-1 * M)
        Nspr[2, j] = Nspr[2, j - 1] * exp(-1 * (M + 
                                                  sum(F_fract_flt * F_x * fish_sel[j - 1, ])))
      }
      Nspr[1, n_ages] = Nspr[1, n_ages - 1] * 
        exp(-1 * M)/(1 - exp(-1 * M))
      Nspr[2, n_ages] = Nspr[2, n_ages - 1] * 
        exp(-1 * (M + sum(F_fract_flt * F_x * fish_sel[n_ages - 1, ])))/
        (1 -exp(-1 * (M + sum(F_fract_flt * F_x * fish_sel[n_ages, ]))))
      for (j in 1:n_ages) {
        SB_age[1, j] = Nspr[1, j] * WAA[j] * MatAA[j] * exp(-t_spwn * 
                                                              M)
        SB_age[2, j] = Nspr[2, j] * WAA[j] * MatAA[j] * exp(-t_spwn * 
                                                              (M + sum(F_fract_flt * F_x * fish_sel[j, 
                                                              ])))
      }
      SB0 = sum(SB_age[1, ])
      SB_F_x = sum(SB_age[2, ])
      SPR = SB_F_x/SB0
      sprpen = 100 * (SPR - SPR_x)^2
      RTMB::REPORT(SB_age)
      RTMB::REPORT(Nspr)
      RTMB::REPORT(SB0)
      RTMB::REPORT(SB_F_x)
      RTMB::REPORT(F_x)
      RTMB::REPORT(SPR)
      return(sprpen)
    }
    single_region_BH_Fmsy1 <- function (par_list) {
      "c" <- RTMB::ADoverload("c")
      "[<-" <- RTMB::ADoverload("[<-")
      RTMB::getAll(par_list, data_list)
      n_ages = dim(fish_sel)[1]
      Fmsy = exp(log_Fmsy)
      SB_age = Nspr = array(0, dim = c(2, n_ages))
      CAA = base::rep(0, n_ages)
      Nspr[, 1] = 1 * sex_ratio_f
      for (j in 2:(n_ages - 1)) {
        Nspr[1, j] = Nspr[1, j - 1] * exp(-1 * M)
        Nspr[2, j] = Nspr[2, j - 1] * exp(-1 * (M + 
                                                  sum(F_fract_flt * Fmsy * fish_sel[j - 1, ])))
      }
      Nspr[1, n_ages] = Nspr[1, n_ages - 1] * exp(-1 * M)/(1 - exp(-1 * M))
      Nspr[2, n_ages] = Nspr[2, n_ages - 1] * (exp(-1 * (M + sum(F_fract_flt * Fmsy * fish_sel[n_ages - 1, ])))/
                                                 (1 - exp(-1 * (M + sum(F_fract_flt * Fmsy * 
                                                                          fish_sel[n_ages, ])))))
      for (j in 1:n_ages) {
        tmp_F = sum(F_fract_flt * Fmsy * fish_sel[j, ])
        tmp_Z = tmp_F + M
        SB_age[1, j] = Nspr[1, j] * WAA[j] * MatAA[j] * exp(-t_spwn * 
                                                              M)
        SB_age[2, j] = Nspr[2, j] * WAA[j] * MatAA[j] * exp(-t_spwn * 
                                                              tmp_Z)
        CAA[j] = Nspr[2, j] * (tmp_F/tmp_Z) * (1 - exp(-tmp_Z))
      }
      SBPR_0 = sum(SB_age[1, ])
      SBPR_F = sum(SB_age[2, ])
      Req = R0 * ((4 * h * SBPR_F) - (1 - h) * SBPR_0)/((5 * h - 
                                                           1) * SBPR_F)
      Yield = sum(CAA * WAA) * Req
      Bmsy = SBPR_F * Req
      B0 = SBPR_0 * R0
      obj_fun = -Yield
      RTMB::REPORT(SB_age)
      RTMB::REPORT(Nspr)
      RTMB::REPORT(SBPR_0)
      RTMB::REPORT(SBPR_F)
      RTMB::REPORT(Fmsy)
      RTMB::REPORT(Yield)
      RTMB::REPORT(Bmsy)
      RTMB::REPORT(B0)
      RTMB::REPORT(Req)
      return(obj_fun)
    }
    
    if (what == "SPR") {
            data_list$SPR_x <- SPR_x
      par_list <- list()
      par_list$log_F_x <- log(0.1)
      
      obj <- RTMB::MakeADFun(func=single_region_SPR1, 
                             parameters = par_list, map = NULL, silent = TRUE)
      obj$optim <- stats::nlminb(obj$par, obj$fn, obj$gr,
                                 control = list(iter.max=2000, eval.max=4000))
      
      if (obj$optim$convergence != 0 ||
        !is.finite(obj$optim$objective) ||
        max(abs(obj$gr(obj$optim$par))) > 1e-4) {
        stop("Reference point optimization failed.")
      }
      obj$rep <- obj$report(obj$optim$par)
      f_ref_pt[1] <- obj$rep$F_x
      b_ref_pt[1] <- obj$rep$SB_F_x * rep$R0
      virgin_b_ref_pt[1] <- obj$rep$SB0 * rep$R0
    }
    if (what == "BH_MSY") {
      data_list$h <- h_trans
      data_list$R0 <- rep$R0
      par_list <- list()
      par_list$log_Fmsy <- log(0.1)
      obj <- RTMB::MakeADFun(single_region_BH_Fmsy1, 
                             parameters = par_list, map = NULL, 
                             silent = TRUE)
      obj$optim <- stats::nlminb(obj$par, obj$fn, obj$gr,
                                 control = list(iter.max=2000, eval.max=4000))
      
      if (obj$optim$convergence != 0 ||
        !is.finite(obj$optim$objective) ||
        max(abs(obj$gr(obj$optim$par))) > 1e-4) {
        stop("Reference point optimization failed.")
      }
      obj$rep <- obj$report(obj$optim$par)
      f_ref_pt[1] <- obj$rep$Fmsy
      b_ref_pt[1] <- obj$rep$Bmsy
      virgin_b_ref_pt[1] <- obj$rep$B0
    }
  }
  return(list(f_ref_pt = f_ref_pt, b_ref_pt = b_ref_pt, 
              virgin_b_ref_pt = virgin_b_ref_pt,report = obj$rep))
}

## Jitter
do_jitter1 <- function (data, parameters, mapping, random = NULL, sd, n_jitter,
                        n_newton_loops=0, do_par, n_cores, par_vec = NULL) 
{
  jitter_all <- data.frame()
  obj <- RTMB::MakeADFun(func = nll, parameters = parameters, 
                         map = mapping, random = random, silent = TRUE)
  if (do_par == FALSE) {
    for (i in 1:n_jitter) {
      if (is.null(par_vec)) 
        jitter_pars <- obj$par + stats::rnorm(length(obj$par), 
                                              0, sd)
      else jitter_pars <- par_vec + stats::rnorm(length(obj$par), 
                                                 0, sd)
      optim <- stats::nlminb(jitter_pars, obj$fn, obj$gr, 
                             control = list(iter.max = 2000, eval.max = 4000))
      if(optim$convergence==0&&is.finite(optim$objective)&&
        all(is.finite(optim$par))&&is.finite(max(abs(obj$gr(optim$par))))&&
        max(abs(obj$gr(optim$par)))>1e-4){
        try_improve <- tryCatch({
          oldPar <- optim$par
          oldObj <- optim$objective

          for (j in seq_len(n_newton_loops)) {
            g <- as.numeric(obj$gr(oldPar))
            h <- optimHess(oldPar, fn = obj$fn, 
                          gr = obj$gr)
            newPar <- optim$par - solve(h, g)
            
            if(all(is.finite(newPar))){
            newObj <- obj$fn(newPar)
              if(is.finite(newObj) && newObj<oldObj){
                optim$par <- newPar
                optim$objective <- newObj
              }
            }
          }
        }, error = function(e) e, warning = function(w) w)
      }
      optim$objective <- obj$fn(optim$par)
      obj$fn(optim$par)
      optimized_parameters <- obj$env$parList(optim$par)
      obj$sd_rep <- RTMB::sdreport(obj)
      plr1 <- as.list(obj$sd_rep, "Est", report=TRUE)
      jitter_ts_df <- data.frame(
        Year = data$years,
        SSB = as.numeric(plr1$SSB),
        Rec = as.numeric(plr1$Rec))
      jitter_ts_df$jitter  <-  i
      jitter_ts_df$Hessian  <-  obj$sd_rep$pdHess
      jitter_ts_df$jnLL  <-  optim$objective
      jitter_ts_df$Max_Gradient <-  max(abs(obj$sd_rep$gradient.fixed))
      jitter_ts_df$Convergence <- optim$convergence
      jitter_ts_df$Optim_Message <- optim$message
      jitter_ts_df$Optim_Parameters <- I(rep(list(optimized_parameters), nrow(jitter_ts_df)))
      jitter_ts_df$Optim_Par <- I(rep(list(optim$par), nrow(jitter_ts_df)))
      
      jitter_all <- rbind(jitter_all, jitter_ts_df)
    }
  }
  if (do_par == TRUE) {
    future::plan(future::multisession, workers = n_cores)
    progressr::with_progress({
      p <- progressr::progressor(along = 1:n_jitter)
      jitter_all <- future.apply::future_lapply(1:n_jitter, 
                                                function(i) {
                                                  obj <- RTMB::MakeADFun(func = nll, 
                                                                         parameters = parameters, map = mapping, random = random, 
                                                                         silent = TRUE)
                                                  if (is.null(par_vec)) 
                                                    jitter_pars <- obj$par + stats::rnorm(length(obj$par), 
                                                                                          0, sd)
                                                  else jitter_pars <- par_vec + stats::rnorm(length(obj$par), 
                                                                                             0, sd)
                                                  optim <- stats::nlminb(jitter_pars, obj$fn, 
                                                                         obj$gr, control = list(iter.max = 2000, eval.max = 4000))
                                                  if(optim$convergence==0&&is.finite(optim$objective)&&
                                                    all(is.finite(optim$par))&&is.finite(max(abs(obj$gr(optim$par))))&&
                                                    max(abs(obj$gr(optim$par)))>1e-4){
                                                    try_improve <- tryCatch({
                                                      oldPar <- optim$par
                                                      oldObj <- optim$objective

                                                      for (j in seq_len(n_newton_loops)) {
                                                        g <- as.numeric(obj$gr(oldPar))
                                                        h <- optimHess(oldPar, fn = obj$fn, 
                                                                      gr = obj$gr)
                                                        newPar <- optim$par - solve(h, g)
                                                        
                                                        if(all(is.finite(newPar))){
                                                        newObj <- obj$fn(newPar)
                                                          if(is.finite(newObj) && newObj<oldObj){
                                                            optim$par <- newPar
                                                            optim$objective <- newObj
                                                          }
                                                        }
                                                      }
                                                    }, error = function(e) e, warning = function(w) w)
                                                  }
                                                  optim$objective <- obj$fn(optim$par)
                                                  obj$fn(optim$par)
                                                  optimized_parameters <- obj$env$parList(optim$par)
                                                  obj$sd_rep <- RTMB::sdreport(obj)
                                                  plr1 <- as.list(obj$sd_rep, "Est", report=TRUE)
                                                  jitter_ts_df <- data.frame(
                                                    Year = data$years,
                                                    SSB = as.numeric(plr1$SSB),
                                                    Rec = as.numeric(plr1$Rec))
                                                  jitter_ts_df$jitter  <-  i
                                                  jitter_ts_df$Hessian  <-  obj$sd_rep$pdHess
                                                  jitter_ts_df$jnLL  <-  optim$objective
                                                  jitter_ts_df$Max_Gradient <-  max(abs(obj$sd_rep$gradient.fixed))
                                                  jitter_ts_df$Convergence <- optim$convergence
                                                  jitter_ts_df$Optim_Message <- optim$message
                                                  jitter_ts_df$Optim_Parameters <- I(rep(list(optimized_parameters), nrow(jitter_ts_df)))
                                                  jitter_ts_df$Optim_Par <- I(rep(list(optim$par), nrow(jitter_ts_df)))
                                                  p()
                                                  jitter_ts_df
                                                }, future.seed = TRUE) %>% bind_rows()
      future::plan(future::sequential)
    })
  }
  return(jitter_all)
}

## likelihood profiles
do_likelihood_profile1 <- function (data, parameters, mapping, random = NULL, what, idx = NULL, 
                                    min_val, max_val, inc = 0.05, do_par = TRUE, n_cores = NULL) 
{
  if (min_val > max_val) {
    stop("`min_val` is greater than `max_val`. This likely occurred because you are profiling a log-transformed parameter. 
         Try swapping the values: use the current `min_val` as `max_val`, and vice versa.")
  }
  vals <- seq(min_val, max_val, inc)
  jnLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, 
                                                                    NULL))
  rec_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, 
                                                                       NULL))
  Catch_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, 
                                                                         NULL))
  FishLen_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, 
                                                                           NULL))
  FishIdx_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, 
                                                                           NULL))
  if (do_par == FALSE) {
    for (j in 1:length(vals)) {
      
      local_parameters <- parameters
      local_mapping <- mapping
      
      if (!is.null(dim(local_parameters[[what]]))) {
        local_parameters[[what]] <- do.call(`[<-`, c(list(local_parameters[[what]]), 
                                               idx, list(vals[j])))
        counter <- 1
        map_parameter <- do.call(`[<-`, c(list(local_parameters[[what]]), 
                                          idx, list(NA)))
        non_na <- which(!is.na(map_parameter))
        for (i in 1:length(non_na)) {
          map_parameter[non_na[i]] <- counter
          counter <- counter + 1
        }
        local_mapping[[what]] <- factor(map_parameter)
      }else {
        local_parameters[[what]] <- vals[j]
        local_mapping[[what]] <- factor(NA)
      }
      SPoRC_rtmb_model <- RTMB::MakeADFun(func = nll 
                                          , parameters = local_parameters, map = local_mapping, 
                                          random = random, silent = TRUE)
      tryCatch({
        SPoRC_optim <- stats::nlminb(SPoRC_rtmb_model$par, 
                                     SPoRC_rtmb_model$fn, SPoRC_rtmb_model$gr,
                                     control = list(iter.max = 2000, eval.max = 4000))
        
        for (r in 1:5) {
          if (SPoRC_optim$convergence == 0 && max(abs(SPoRC_rtmb_model$gr(SPoRC_optim$par))) < 1e-4) break
          SPoRC_optim <- stats::nlminb(SPoRC_optim$par, SPoRC_rtmb_model$fn, SPoRC_rtmb_model$gr,
                                       control = list(iter.max = 2000, eval.max = 4000))
        }
        
        if(max(abs(SPoRC_rtmb_model$gr(SPoRC_optim$par)))>1e-4){
          tryCatch({
            oldPar <- SPoRC_optim$par
            oldObj <- SPoRC_optim$objective
            
            g <- SPoRC_rtmb_model$gr(SPoRC_optim$par)
            h <- optimHess(SPoRC_optim$par, fn=SPoRC_rtmb_model$fn, gr=SPoRC_rtmb_model$gr)
            
            newPar <- oldPar- solve(h,g)
            
            if(all(is.finite(newPar))){
              newObj <- SPoRC_rtmb_model$fn(newPar)
              
              if(is.finite(newObj) && newObj<oldObj){
                SPoRC_optim$par <- newPar
                SPoRC_optim$objective <- newObj
              }
            }
          }, error = function(e) NULL)
        }
        
        SPoRC_optim$objective <- SPoRC_rtmb_model$fn(SPoRC_optim$par)
        max_grad <- max(abs(SPoRC_rtmb_model$gr(SPoRC_optim$par)))
        SPoRC_rtmb_model$sd_rep <- RTMB::sdreport(SPoRC_rtmb_model)
        plr1 <- as.list(SPoRC_rtmb_model$sd_rep, "Est", report=TRUE)
        
        jnLL[j, 1] <- SPoRC_optim$objective
        rec_nLL[j, 1] <- plr1$nll.recdevs
        Catch_nLL[j, 1] <- plr1$nll.catch
        FishLen_nLL[j, 1] <- plr1$nll.length
        FishIdx_nLL[j, 1] <- plr1$nll.index
        
        print(paste("Likelihood profile is at:", round(j/length(vals) * 
                                                         100, 2), "%"))
      }, error = function(e) {
        message("Failed to optimize: ", e$message)
      })
    }
  }
  if (do_par == TRUE) {
    future::plan(future::multisession, workers = n_cores)
    progressr::with_progress({
      p <- progressr::progressor(along = 1:length(vals))
      profile_results <- future.apply::future_lapply(1:length(vals), 
                                                     function(j) {
                                                       local_parameters <- parameters
                                                       local_mapping <- mapping
                                                       result <- list(j = j, prof_val = vals[j], success = FALSE, 
                                                                      jnLL = NA, rec_nLL = NA, Catch_nLL = data.frame(),
                                                                      FishLen_nLL = data.frame(), FishIdx_nLL = data.frame())
                                                       if (!is.null(dim(local_parameters[[what]]))) {
                                                         local_parameters[[what]] <- do.call(`[<-`, 
                                                                                             c(list(local_parameters[[what]]), idx, 
                                                                                               list(vals[j])))
                                                         counter <- 1
                                                         map_parameter <- do.call(`[<-`, c(list(local_parameters[[what]]), 
                                                                                           idx, list(NA)))
                                                         non_na <- which(!is.na(map_parameter))
                                                         for (i in 1:length(non_na)) {
                                                           map_parameter[non_na[i]] <- counter
                                                           counter <- counter + 1
                                                         }
                                                         local_mapping[[what]] <- factor(map_parameter)
                                                       } else {
                                                         local_parameters[[what]] <- vals[j]
                                                         local_mapping[[what]] <- factor(NA)
                                                       }
                                                       tryCatch({
                                                         SPoRC_rtmb_model <- RTMB::MakeADFun(func = nll 
                                                                                             , parameters = local_parameters, 
                                                                                             map = local_mapping, 
                                                                                             random = random, silent = TRUE)
                                                         SPoRC_optim <- stats::nlminb(SPoRC_rtmb_model$par, 
                                                                                      SPoRC_rtmb_model$fn, SPoRC_rtmb_model$gr,
                                                                                      control = list(iter.max = 2000, eval.max = 4000))
                                                         
                                                        for (r in 1:5) {
                                                           if (SPoRC_optim$convergence == 0 && max(abs(SPoRC_rtmb_model$gr(SPoRC_optim$par))) < 1e-4) break
                                                           SPoRC_optim <- stats::nlminb(SPoRC_optim$par, SPoRC_rtmb_model$fn, SPoRC_rtmb_model$gr,
                                                                                        control = list(iter.max = 2000, eval.max = 4000))
                                                         }
                                                         
                                                         if(max(abs(SPoRC_rtmb_model$gr(SPoRC_optim$par)))>1e-4){
                                                           tryCatch({
                                                             oldPar <- SPoRC_optim$par
                                                             oldObj <- SPoRC_optim$objective
                                                             
                                                             g <- SPoRC_rtmb_model$gr(SPoRC_optim$par)
                                                             h <- optimHess(SPoRC_optim$par, fn=SPoRC_rtmb_model$fn, gr=SPoRC_rtmb_model$gr)
                                                             
                                                             newPar <- oldPar- solve(h,g)
                                                             
                                                             if(all(is.finite(newPar))){
                                                               newObj <- SPoRC_rtmb_model$fn(newPar)
                                                               
                                                               if(is.finite(newObj) && newObj<oldObj){
                                                                 SPoRC_optim$par <- newPar
                                                                 SPoRC_optim$objective <- newObj
                                                               }
                                                             }
                                                           }, error = function(e) NULL)
                                                         }
                                                         SPoRC_optim$objective <- SPoRC_rtmb_model$fn(SPoRC_optim$par)
                                                         max_grad <- max(abs(SPoRC_rtmb_model$gr(SPoRC_optim$par)))
                                                         SPoRC_rtmb_model$sd_rep <- RTMB::sdreport(SPoRC_rtmb_model)
                                                         plr1 <- as.list(SPoRC_rtmb_model$sd_rep, "Est", report=TRUE)
                                                         
                                                         result$jnLL <- SPoRC_optim$objective
                                                         result$rec_nLL <- plr1$nll.recdevs
                                                         result$Catch_nLL <- plr1$nll.catch
                                                         result$FishLen_nLL <- plr1$nll.length
                                                         result$FishIdx_nLL <- plr1$nll.index
                                                         result$success <- TRUE
                                                       }, error = function(e) {
                                                         result$error_msg <- e$message
                                                       })
                                                       p(sprintf("j=%g", j))
                                                       return(result)
                                                     }, future.seed = TRUE)
    })
    for (result in profile_results) {
      if (result$success) {
        j <- result$j
        jnLL[j, 1] <- result$jnLL
        rec_nLL[j, 1] <- result$rec_nLL
        Catch_nLL[j, 1] <- result$Catch_nLL
        FishLen_nLL[j, 1] <- result$FishLen_nLL
        FishIdx_nLL[j, 1] <- result$FishIdx_nLL
      }
      else {
        message("Failed iteration ", result$j, " (value = ", 
                result$prof_val, "): ", result$error_msg)
      }
    }
    future::plan(future::sequential)
    message("Parallel processing completed.")
  }
  jnLL_df <- reshape2::melt(jnLL) %>% dplyr::select(-Var2) %>% 
    dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = "jnLL")
  rec_nLL_df <- reshape2::melt(rec_nLL) %>% dplyr::select(-Var2) %>% 
    dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = "RecPen")
  Catch_nLL_df <- reshape2::melt(Catch_nLL) %>% dplyr::select(-Var2) %>% 
    dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = "Catch")
  FishLen_nLL_df <- reshape2::melt(FishLen_nLL) %>% dplyr::select(-Var2) %>% 
    dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = "FishLen")
  FishIdx_nLL_df <- reshape2::melt(FishIdx_nLL) %>% dplyr::select(-Var2) %>% 
    dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = "FishIdx")
  
  profile_list <- list(jnLL_df = jnLL_df, rec_nLL_df = rec_nLL_df, 
                       Catch_nLL_df = Catch_nLL_df, FishLen_nLL_df = FishLen_nLL_df, 
                       FishIdx_nLL_df = FishIdx_nLL_df)
  return(profile_list)
}

## retrospective
do_retrospective1 <- function (n_retro, data, parameters, mapping, random = NULL, do_par=FALSE, 
                               n_cores, newton_loops = 6, do_francis = FALSE, n_francis_iter = NULL,
                               do_sdrep = TRUE) 
{
  
  truncate_yr <- function (j, data, parameters, mapping)
  {
    retro_data <- data
    retro_parameters <- parameters
    retro_mapping <- mapping
    
    retro_data$years <- data$years[1:(length(data$years) - j)]
    
    retro_parameters$RecDevs <- parameters$RecDevs[seq_len(length(parameters$RecDevs) - j)]
    
    if (any(names(retro_mapping) == "RecDevs")) {
      # trim the *map* (factor, with year 1 kept as NA), not the parameter values
      retro_mapping$RecDevs <- droplevels(retro_mapping$RecDevs[seq_len(length(retro_mapping$RecDevs) - j)])}
    
    retro_data$catch <- data$catch[1:(length(data$catch) - j)]
    
    retro_data$index.yrs <- data$index.yrs[data$index.yrs<=max(retro_data$years)]
    retro_data$index.obs <- data$index.obs[data$index.yrs<=max(retro_data$years)]
    retro_data$index.idx <- match(retro_data$index.yrs, retro_data$years)
    
    retro_data$length.yrs <- data$length.yrs[data$length.yrs<=max(retro_data$years)]
    retro_data$length.obs <- data$length.obs[data$length.yrs<=max(retro_data$years),,drop=FALSE]
    retro_data$length.nsamps <- data$length.nsamps[data$length.yrs<=max(retro_data$years)]
    retro_data$length.idx <- match(retro_data$length.yrs, retro_data$years) 
    
    retro_parameters$logF <- parameters$logF[seq_len(length(data$years) - j)]
    
    retro_parameters$logq <- parameters$logq
    
    return(list(retro_data = retro_data, retro_parameters = retro_parameters, 
                retro_mapping = retro_mapping))
  }
  
  fit_model <- function (data, parameters, mapping, random = NULL, newton_loops = 3, 
                         silent = TRUE, do_optim = TRUE) 
  {
    
    retro_env <- new.env(parent = environment(nll))
    retro_env$dat <- data
    
    nll_retro <- nll
    environment(nll_retro) <- retro_env
    
    obj <- RTMB::MakeADFun(func=nll_retro, parameters = parameters, 
                           map = mapping, random = random, silent = silent)
    if (do_optim == TRUE) {
      optim <- stats::nlminb(obj$par, obj$fn, obj$gr,
                             control = list(iter.max=2000, eval.max=4000))
      if(is.finite(max(abs(obj$gr(optim$par))))&&max(abs(obj$gr(optim$par)))>1e-4){
        tryCatch({
          oldPar <- optim$par
          oldObj <- optim$objective
          
          g <- obj$gr(oldPar)
          h <- optimHess(oldPar, fn=obj$fn, gr=obj$gr)
          
          newPar <- oldPar- solve(h,g)
          
          if(all(is.finite(newPar))){
            newObj <- obj$fn(newPar)
            
            if(is.finite(newObj) && newObj<oldObj){
              optim$par <- newPar
              optim$objective <- newObj
            }else{obj$fn(oldPar)}
          }else{obj$fn(oldPar)}
        }, error = function(e) {
          obj$fn(optim$par)
          NULL
        })
      }
    }
    optim$objective <- obj$fn(optim$par)
    obj$optim <- optim
    obj$sd_rep <- sdreport(obj)
    obj$rep <- as.list(obj$sd_rep, "Est", report=TRUE)
    return(obj)
  }
  
  if (do_par == FALSE) {
    retro_all <- data.frame()
    for (j in 0:n_retro) {
      init <- truncate_yr(j = j, data = data, parameters = parameters, 
                          mapping = mapping)
      start_col <- length(init$retro_data$years)
      if (do_francis == FALSE) {
        SPoRC_rtmb_model <- fit_model(data = init$retro_data, 
                                      parameters = init$retro_parameters, mapping = init$retro_mapping, 
                                      random = random, newton_loops = newton_loops, 
                                      silent = TRUE)
        rep <- SPoRC_rtmb_model$rep
      }
      
      retro_tmp <- data.frame(
        Region = 1, 
        Year = init$retro_data$years,
        value = as.numeric(rep$SSB),
        Type = "SSB",
        peel = j
      ) %>% 
        bind_rows(
          data.frame(
            Region = 1,
            Year = init$retro_data$years,
            value = as.numeric(rep$Rec),
            Type = "Recruitment",
            peel = j
          )
        )
      if (do_sdrep == TRUE) {
        #sdrep <- RTMB::sdreport(SPoRC_rtmb_model)
        retro_tmp <- retro_tmp %>% dplyr::mutate(pdHess = SPoRC_rtmb_model$sd_rep$pdHess, 
                                                 max_grad = max(abs(SPoRC_rtmb_model$sd_rep$gradient.fixed)),
                                                 convergence = SPoRC_rtmb_model$optim$convergence,
                                                 objective = SPoRC_rtmb_model$optim$objective)
      }
      retro_all <- rbind(retro_all, retro_tmp)
    }
  }
  if (do_par == TRUE) {
    future::plan(future::multisession, workers = n_cores)
    progressr::with_progress({
      p <- progressr::progressor(along = 0:n_retro)
      retro_all <- future.apply::future_lapply(0:n_retro, 
                                               function(j) {
                                                 init <- truncate_yr(j = j, data = data, parameters = parameters, 
                                                                     mapping = mapping)
                                                 start_col <- length(init$retro_data$years)
                                                 
                                                 if (do_francis == FALSE) {
                                                   SPoRC_rtmb_model <- fit_model(data = init$retro_data, 
                                                                                 parameters = init$retro_parameters, mapping = init$retro_mapping, 
                                                                                 random = random, newton_loops = newton_loops, 
                                                                                 silent = TRUE)
                                                   rep <- SPoRC_rtmb_model$rep
                                                 }
                                                 retro_tmp <- data.frame(
                                                   Region = 1, 
                                                   Year = init$retro_data$years,
                                                   value = as.numeric(rep$SSB),
                                                   Type = "SSB",
                                                   peel = j
                                                 ) %>% 
                                                   bind_rows(
                                                     data.frame(
                                                       Region = 1,
                                                       Year = init$retro_data$years,
                                                       value = as.numeric(rep$Rec),
                                                       Type = "Recruitment",
                                                       peel = j
                                                     )
                                                   )
                                                 if (do_sdrep == TRUE) {
                                                   #sdrep <- RTMB::sdreport(SPoRC_rtmb_model)
                                                   retro_tmp <- retro_tmp %>% dplyr::mutate(pdHess = SPoRC_rtmb_model$sd_rep$pdHess, 
                                                                                            max_grad = max(abs(SPoRC_rtmb_model$sd_rep$gradient.fixed)),
                                                                                            convergence = SPoRC_rtmb_model$optim$convergence,
                                                                                            objective = SPoRC_rtmb_model$optim$objective)
                                                 }
                                                 p()
                                                 retro_tmp
                                               }, future.seed = TRUE) %>% bind_rows()
      future::plan(future::sequential)
    })
  }
  return(retro_all)
}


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

#### 5 model fitting and quick diags ####
starttime <- Sys.time()
## fixed parameters

mapping <- list(M=factor(NA), CV_len=factor(NA), h=factor(NA), logSigmaF=factor(NA), logSigmaR=factor(NA), 
  logSigmaC=factor(NA), logSigmaIdx=factor(NA), RecDevs=factor(c(NA, seq(2:length(par$RecDevs)))))
  
if(dat$selex=="logistic"){
  #RTMB::TapeConfig(comparison="tape")
  mapping$log.desc <- factor(NA)
}
# random effects
random <- "RecDevs"

obj <- MakeADFun(nll,par, random = random, map = mapping, silent = TRUE)
fit <- nlminb(obj$par,obj$fn,obj$gr,
              control = list(iter.max = 2000, eval.max = 4000))
if(max(abs(obj$gr(fit$par)))>1e-4){
  tryCatch({
    oldPar <- fit$par
    oldObj <- fit$objective
    
    g <- obj$gr(fit$par)
    he <- optimHess(fit$par, fn=obj$fn, gr=obj$gr)
    
    newPar <- oldPar- solve(he,g)
    
    if(all(is.finite(newPar))){
      newObj <- obj$fn(newPar)
      
      if(is.finite(newObj) && newObj<oldObj){
        fit$par <- newPar
        fit$objective <- newObj
      }
    }
  }, error = function(e) NULL)
  fit_new <- nlminb(start = fit$par,objective = obj$fn,gradient = obj$gr,
                    control = list(iter.max = 2000, eval.max = 4000))


if(is.finite(fit_new$objective)&&fit_new$objective<fit$objective){fit<-fit_new}

obj$fn(fit$par)}
endtime <- Sys.time()
runtime <- endtime-starttime
round(runtime,2)
sdrep <- sdreport(obj, silent = F)

pl <- as.list(sdrep, "Est")
plr <- as.list(sdrep, "Est", report=TRUE)
plr_se <- as.list(sdrep, "Std. Error", report = TRUE)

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
                                pdHess = sdrep$pdHess,convergence = fit$convergence,message = fit$message),runtime = runtime),
        file.path(outdir, "fit_state.rds"))


#### 6 jitter analysis ####

n_cores <- 6; sd <- 0.20; n_jitter <- 50; pars <- obj$env$parList(fit$par)
starttime <- Sys.time()
jit <- do_jitter1(data = dat, parameters = pars, mapping = mapping, random = random, 
           sd = sd, n_jitter = n_jitter, do_par = TRUE, n_cores = n_cores)
endtime <- Sys.time(); runtime <- endtime-starttime; round(runtime,2)

# Refit from the best valid jitter only when it improves on the step-5 fit.
jit2 <- NULL
runtime_jitter2 <- NULL
jitter_runs <- jit[!duplicated(jit$jitter), ]
valid_jitters <- with(jitter_runs,
                      !is.na(Convergence) & Convergence == 0 &
                        !is.na(Hessian) & Hessian & is.finite(Max_Gradient) &
                        Max_Gradient <= 1e-4 & is.finite(jnLL))
if (any(valid_jitters)) {
  valid_rows <- which(valid_jitters)
  best_jitter_row <- valid_rows[which.min(jitter_runs$jnLL[valid_rows])]
  if (jitter_runs$jnLL[best_jitter_row] < fit$objective) {
    jitter_start <- jitter_runs$Optim_Par[[best_jitter_row]]
    jitter_refit <- nlminb(start = jitter_start, objective = obj$fn, gradient = obj$gr,
                           control = list(iter.max = 2000, eval.max = 4000))
    jitter_refit_gradient <- max(abs(obj$gr(jitter_refit$par)))
    obj$fn(jitter_refit$par)
    jitter_refit_sdrep <- sdreport(obj, silent = TRUE)

    if (jitter_refit$convergence == 0 && is.finite(jitter_refit$objective) &&
        jitter_refit_gradient <= 1e-4 && isTRUE(jitter_refit_sdrep$pdHess) &&
        jitter_refit$objective < fit$objective) {
      fit <- jitter_refit
      sdrep <- jitter_refit_sdrep
      pl <- as.list(sdrep, "Est")
      plr <- as.list(sdrep, "Est", report = TRUE)
      plr_se <- as.list(sdrep, "Std. Error", report = TRUE)
      BH_RP <- Get_Reference_Points1(data = dat, rep = plr, SPR_x = 0.4,
                                     M = par$M, h_trans = par$h)
      SPR_RP <- Get_Reference_Points1(data = dat, rep = plr, SPR_x = 0.4,
                                      M = par$M, h_trans = par$h, what = "SPR")
      pars <- obj$env$parList(fit$par)

      saveRDS(list(BH_RP = BH_RP, SPR_RP = SPR_RP, fit = fit$par,
                   plr = plr[c("SSB", "Rec", "B", "F", "Bratio", "SSB0", "R0")],
                   plr_se = plr_se[c("SSB", "Rec", "B", "F", "Bratio", "SSB0", "R0")]),
              paste0(outdir, "/outputs.rds"))
      saveRDS(list(dat = dat, par_template = par, mapping = mapping, random = random,
                   fit = fit, fit_par = fit$par,
                   diagnostics = list(objective = obj$fn(fit$par),
                                      max_gradient = max(abs(obj$gr(fit$par))),
                                      pdHess = sdrep$pdHess, convergence = fit$convergence,
                                      message = fit$message), runtime = runtime),
              file.path(outdir, "fit_state.rds"))
      message("Accepted jitter start and updated fit; objective = ", fit$objective)

      starttime_jitter2 <- Sys.time()
      jit2 <- do_jitter1(data = dat, parameters = pars, mapping = mapping, random = random,
        sd = sd, n_jitter = n_jitter, do_par = TRUE, n_cores = n_cores)
      runtime_jitter2 <- Sys.time() - starttime_jitter2
      saveRDS(list(jit = jit2, runtime = runtime_jitter2),
        file.path(outdir, "jitter_results_2.rds"))
    } else {
      obj$fn(fit$par)
      message("Jitter candidate refit did not pass convergence checks; retaining step-5 fit.")
    }
  } else {
    message("No valid jitter improved the step-5 objective; retaining step-5 fit.")
  }
} else {
  message("No jitter passed convergence, Hessian, and gradient checks; retaining step-5 fit.")
}

if (!is.null(jit2)) {
  jit0 <- jit
  runtime0 <- runtime

  jit <- jit2
  runtime <- runtime_jitter2
}

table(round(jit$jnLL, 3))
sum(jit$Hessian == FALSE)
range(jit$jnLL)

if (!is.null(jit2)) {
  saveRDS(list(jit = jit, jit0 = jit0,
    runtime = runtime, runtime0 = runtime0),
    file.path(outdir, "jitter_results.rds"))
} else {
  saveRDS(list(jit = jit, runtime = runtime),
    file.path(outdir, "jitter_results.rds"))
}

#### 7 likelihood profiles (M and h) ####
## change range of M based on your data

lo <- if(!is.null(input$M_lo)) input$M_lo else round(par$M*0.85, 2)
hi <- if(!is.null(input$M_hi)) input$M_hi else round(par$M*1.15, 2)

what <- c("M","h","logq","logR0"); min_val <- c(lo,0.5,pars$logq-0.5,pars$logR0-0.5); 
max_val <- c(hi,0.9,pars$logq+0.5,pars$logR0+0.5); inc <- c(0.01,0.05,0.1,0.1)

profiles <- list()
starttime <- Sys.time()
for (i in 1:length(what)) {
  cat("Profiling", what[i], "\n")

  profiles[[what[i]]] <- do_likelihood_profile1(data = dat,
                                                parameters = pars,
                                                mapping = mapping,
                                                random = random,
                                                what = what[i],
                                                min_val = min_val[i],
                                                max_val = max_val[i],
                                                inc = inc[i],
                                                do_par = TRUE,
                                                n_cores = n_cores
  )
}
endtime <- Sys.time(); runtime <- endtime-starttime; round(runtime,2)

saveRDS(list(profiles,runtime),paste0(outdir,"/likelihood_profiles.rds"))

#### 8 retrospective ####

n_retro <- 5;
starttime <- Sys.time()
retro <- do_retrospective1(n_retro=n_retro, data=dat, parameters = pars, mapping = mapping, 
                           random = random,do_par = TRUE, n_cores = n_cores)
endtime <- Sys.time(); runtime <- endtime-starttime; round(runtime,2)

unique(retro$peel) 
retro_diff <- as.data.frame(SPoRC::get_retrospective_relative_difference(retro))

mohns_rho <- retro_diff |> filter(peel == (max(Year) - Year)) |>
  group_by(Type, Region) |> summarize(rho = mean(rd))

saveRDS(list(retro,retro_diff, mohns_rho, runtime), paste0(outdir,"/retrospective.rds"))

#### 9 plots ####

# 4 panel catch, index fit, lengths fit and selectivity
{
  #x11()
  #pdf("outputs/model_fits.pdf", width = 8, height = 11)
  wd <- 4000
  ht <- 3000
  re <- 300
  png(paste0(outdir,"/model_fits.png"), width = wd, height = ht, res = re)
  par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
  
  # catch timeseries
  plot(dat$years, dat$catch, pch = 20, type = "h",lwd = 10,
       xlab = "Year", ylab = "Catch (Metric tons)", col = "gray70",
       main = "Catch time series")
  
  # cpue residuals
  plot(dat$index.yrs, dat$index.obs, pch = 20,
       xlab = "Year", ylab = "Abundance index",
       main = "Observed vs Predicted abundance index",
    ylim = c(min(plr$IndexPred, dat$index.obs),max(plr$IndexPred, dat$index.obs)))
  lines(dat$index.yrs, plr$IndexPred, col = "red", lwd = 2)
  legend("topright", legend = c("Observed", "Predicted"), 
         col = c("black", "red"), pch = c(20, NA), lty = c(NA, 1), lwd = c(NA, 2))
  
  # length residuals
  plot(dat$length.bins, 
       colSums(dat$length.obs)/sum(colSums(dat$length.obs)), 
       type = "h", lwd = 6, col = "gray70",
       xlab = "Length (cm)", ylab = "Proportion", 
       main = "Aggregated Length Composition")
  lines(dat$length.bins, 
        colSums(matrix(plr$Pmat, nrow = length(dat$length.idx),ncol = length(dat$length.bins))
                                 *dat$length.nsamps)/sum(dat$length.nsamps)
        , col = "red", lwd = 2.5, type = "b", pch = 16, cex = 0.6)
  legend("topright", legend = c("Observed", "Predicted"), 
         col = c("gray70", "red"), lwd = c(6, 2.5), lty = c(1, 1), pch = c(NA, 16))
  
  # selectivity 
  Lseq <- seq(0, max(dat$length.bins), length.out = 200)
  if(dat$selex=="dome"){
    wt <- plogis(20 * (Lseq - as.numeric(plr$peak))/(1 + abs(Lseq - as.numeric(plr$peak))))
    Sa <- (1-wt)*exp(-0.5*((Lseq-as.numeric(plr$peak))/as.numeric(plr$ascWid))^2) + 
      wt*exp(-0.5*((Lseq-as.numeric(plr$peak))/exp(fit$par["log.desc"]))^2)
  }else{
    #wt <- plogis(20 * (Lseq - as.numeric(plr$peak))/(1 + abs(Lseq - as.numeric(plr$peak))))
    #Sa <- (1-wt)*exp(-0.5*((Lseq-as.numeric(plr$peak))/as.numeric(plr$ascWid))^2) + 
    #  wt*exp(-0.5*((Lseq-as.numeric(plr$peak))/1e4)^2)
    Sa <- 1 / (1 + exp(-log(19) * (Lseq - plr$SL50) / (plr$SL95 - plr$SL50)))
  }
  
  plot(Lseq, Sa, xlab = "Length (cm)", ylab = "Selectivity", 
       main = paste("Selectivity Curve (", dat$selex, ")", sep = ""),
       type = "l", lwd = 2.5, col = "darkblue")
  
  graphics.off()
}

# 2 panel catch residuals and index residuals
{ 
  #x11()
  #pdf("outputs/residuals_plots.pdf", width = 8, height = 8)
  wd <- 3000
  ht <- 4000
  re <- 300
  png(paste0(outdir,"/residuals_plots.png"), width = wd, height = ht, res = re)
  par(mfrow=c(2,1), mar=c(4,4,2,1))
  
  # catch residuals
  resid.catch <- log(dat$catch) - plr$logPredC
  plot(dat$years, resid.catch, pch = 20,
       xlab = "Year", ylab = "Log Residuals",
       main = "Catch Residuals", ylim = c(-1, 1))
  abline(h = 0, col = "red", lty = 1)
  
  # cpue residuals
  resid.index <- log(dat$index.obs) - log(plr$IndexPred)
  plot(dat$index.yrs, resid.index, pch=20, ylim=c(-1,1), main="CPUE Residuals",
       xlab = "Year", ylab = "Log Residuals",)
  abline(h=0, col="red", lty=1)
  graphics.off()
}

# 4 panel biomass, bratio, RecDevs and F
{
  wd <- 4000
  ht <- 3000
  re <- 300
  #x11()
  png(paste0(outdir,"/results_2x2.png"), width = wd, height = ht, res = re)
  par(mfrow=c(2,2))
  # B
  plot(dat$years,plr$B, ylim = c(0,max(plr$B + 1.96 * plr_se$B)), pch=20,
       xlab = "Year",ylab = "Biomass (t)", main = "Total Biomass")
  lines(dat$years,plr$B)
  lines(dat$years,plr$B - 1.96 * plr_se$B, lty=2)
  lines(dat$years,plr$B + 1.96 * plr_se$B, lty=2)
  
  # Bratio
  plot(dat$years,plr$Bratio, 
       ylim = c(0,as.numeric(number(max(plr$Bratio + 1.96 * plr_se$Bratio),0.1))), pch=20,
       xlab = "Year", ylab = expression(Depletion ~ (SSB / SSB[0])), main = "Stock Depletion (Bratio)")
  lines(dat$years,plr$Bratio)
  lines(dat$years,plr$Bratio - 1.96 * plr_se$Bratio, lty=2)
  lines(dat$years,plr$Bratio + 1.96 * plr_se$Bratio, lty=2)
  #abline(h=1, col="red", lty=2)
  abline(h=BH_RP$b_ref_pt/BH_RP$virgin_b_ref_pt, col="red", lty=2)
  text(x = min(dat$years) + 4,y = BH_RP$b_ref_pt/BH_RP$virgin_b_ref_pt,
       labels = expression(SSB[msy] / SSB[0]), pos = 3,col = "black",cex = 0.9)
  
  # recruitment
  plot(dat$years,plr$Rec/1e6, pch=20,
       xlab = "Year", ylab = "Age-0 recruits (Millions)", main = "Recruitment")
  lines(dat$years,plr$Rec/1e6)
  
  # F
  plot(dat$years,plr$F/BH_RP$f_ref_pt, pch=20, 
    ylim = c(0,ifelse(max(plr$F/BH_RP$f_ref_pt + 1.96*plr_se$F/BH_RP$f_ref_pt)+0.5<1,1.2,
      (max(plr$F/BH_RP$f_ref_pt + 1.96*plr_se$F/BH_RP$f_ref_pt)+0.5))),
       xlab = "Year", ylab = "Relative F", main = "Fishing Mortality")
  arrows(dat$years, plr$F/BH_RP$f_ref_pt - 1.96*plr_se$F/BH_RP$f_ref_pt,
         dat$years, plr$F/BH_RP$f_ref_pt + 1.96*plr_se$F/BH_RP$f_ref_pt,
         angle=0, code=3, length=0.02)
  abline(h=1, col="red", lty=2)
  text(x = min(dat$years) + 4,y = 1,
       labels = expression(F[msy]), pos = 3,col = "black",cex = 0.9)
  
  graphics.off()

}

# Jitter analysis
{
  wd <- 4000
  ht <- 3000
  re <- 300
  #jit.p <- jit[!is.na(jit$jnLL)&jit$Convergence==0,]
  jit.p <- jit[!is.na(jit$jnLL)&!((is.na(jit$Convergence)|jit$Convergence!= 0)&jit$jnLL<fit$objective),]
  png(paste0(outdir,"/jitter.png"), width = wd, height = ht, res = re)
  plot(jit.p$jitter, jit.p$jnLL, pch=20, col=ifelse(jit.p$jnLL > min(jit.p$jnLL) + 2, "darkred", "darkblue"),
       xlab = "Jitter run", ylab = "Negative log likelihood value",
       ylim = c(min(jit.p$jnLL)-0.05, min(jit.p$jnLL)+max(2,1.05*diff(range(jit.p$jnLL)))),
       main = "Jitter NLL Distribution"); 
  abline(h=min(jit.p$jnLL))
  legend("topright", legend = c("Converged (Optimal)", "Local minimum (Outlier)", "Min NLL"), 
         col = c("darkblue", "darkred", "black"), 
         pch = c(20, 20, NA), lty = c(NA, NA, 1), bty = "n")
  graphics.off()
}

# likelihood profiles
{
  wd <- 4000
  ht <- 3000
  re <- 300
  ref <- c(pars$M, pars$h, pars$logq, pars$logR0)
  if(length(profiles)>=2){
    for (i in 1:length(profiles)) {
      png(paste0(outdir,"/likelihood_profiles_",
                 ifelse(i==1,"NatM",ifelse(i==2,"Steepbh",
                   ifelse(i==3,"logqCoef","logR0"))),".png"), width = wd, height = ht, res = re)
      plot(as.numeric(seq(min_val[[i]], max_val[[i]], inc[[i]])),
           profiles[[i]]$jnLL_df$value - min(profiles[[i]]$jnLL_df$value, na.rm = T), 
           type = "b", pch = 19, lwd = 2, col = "black", cex = 0.8,
           ylim = c(0, max(3, max(profiles[[i]]$jnLL_df$value - min(profiles[[i]]$jnLL_df$value, na.rm = T),
                           profiles[[i]]$Catch_nLL_df$value - min(profiles[[i]]$Catch_nLL_df$value, na.rm = T),
                           profiles[[i]]$FishLen_nLL_df$value - min(profiles[[i]]$FishLen_nLL_df$value, na.rm = T),
                           profiles[[i]]$FishIdx_nLL_df$value - min(profiles[[i]]$FishIdx_nLL_df$value, na.rm = T),
                           profiles[[i]]$rec_nLL_df$value - min(profiles[[i]]$rec_nLL_df$value, na.rm = T), na.rm = T) * 1.1)),
           xlab = ifelse(i==1,"Natural Mortality (M)",ifelse(i==2,"Steepness (h)",
                   ifelse(i==3,"Catchability coefficient (log)","Unfished Recruitment (log)"))),
           ylab = expression(Delta ~ "Negative Log-Likelihood"),
           main = "Likelihood Profile Components")
      axis(1, at = ref[i], labels = FALSE, col.ticks = "red", lwd.ticks = 3)
      lines(seq(min_val[[i]], max_val[[i]], inc[[i]]), profiles[[i]]$Catch_nLL_df$value - min(profiles[[i]]$Catch_nLL_df$value, na.rm = T), type = "b", pch = 16, col = "red", cex = 0.8, lty = 2)
      lines(seq(min_val[[i]], max_val[[i]], inc[[i]]), profiles[[i]]$FishLen_nLL_df$value - min(profiles[[i]]$FishLen_nLL_df$value, na.rm = T),   type = "b", pch = 17, col = "blue", cex = 0.8, lty = 2)
      lines(seq(min_val[[i]], max_val[[i]], inc[[i]]), profiles[[i]]$FishIdx_nLL_df$value - min(profiles[[i]]$FishIdx_nLL_df$value, na.rm = T),   type = "b", pch = 18, col = "green4", cex = 0.8, lty = 2)
      lines(seq(min_val[[i]], max_val[[i]], inc[[i]]), profiles[[i]]$rec_nLL_df$value - min(profiles[[i]]$rec_nLL_df$value, na.rm = T),   type = "b", pch = 15, col = "orange", cex = 0.8, lty = 2)
      abline(h = 1.92, col = "gray40", lty = 2, lwd = 1.5)
      
      legend("topright", legend = c("Total", "Catch", "Length", "Index", "RecDevs"),
             col = c("black", "red", "blue", "green4", "orange"),
             pch = c(19, 16, 17, 18, 15), lty = c(1, 2, 2, 2, 2), cex = 0.8, bty = "n")
    
      graphics.off()
    }
  }else{
    png(paste0(outdir,"/likelihood_profiles_",
      ifelse(names(profiles)[1]=="M","NatM",
        ifelse(names(profiles)[1]=="h","Steepbh",
          ifelse(names(profiles)[1]=="logq","logqCoef","logR0"))),".png"), width = wd, height = ht, res = re)
    j <- match(names(profiles)[1], what); p=1
    plot(as.numeric(seq(min_val[[j]], max_val[[j]], inc[[j]])),
         profiles[[p]]$jnLL_df$value - min(profiles[[p]]$jnLL_df$value),
         type = "b", pch = 19, lwd = 2, col = "black", cex = 0.8,
         ylim = c(0, max(3, max(profiles[[p]]$jnLL_df$value - min(profiles[[p]]$jnLL_df$value),
                         profiles[[p]]$Catch_nLL_df$value - min(profiles[[p]]$Catch_nLL_df$value),
                         profiles[[p]]$FishLen_nLL_df$value - min(profiles[[p]]$FishLen_nLL_df$value),
                         profiles[[p]]$FishIdx_nLL_df$value - min(profiles[[p]]$FishIdx_nLL_df$value),
                         profiles[[p]]$rec_nLL_df$value - min(profiles[[p]]$rec_nLL_df$value)) * 1.1)),
         xlab = ifelse(j==1,"Natural Mortality (M)",ifelse(j==2,"Steepness (h)",
           ifelse(j==3,"Catchability coefficient (log)","Unfished Recruitment (log)"))),
         ylab = expression(Delta ~ "Negative Log-Likelihood"),
         main = "Likelihood Profile Components")
    
    abline(h = 1.92, col = "gray40", lty = 2, lwd = 1.5)
    lines(seq(min_val[[j]], max_val[[j]], inc[[j]]), profiles[[p]]$Catch_nLL_df$value - min(profiles[[p]]$Catch_nLL_df$value), type = "b", pch = 16, col = "red", cex = 0.8, lty = 2)
    lines(seq(min_val[[j]], max_val[[j]], inc[[j]]), profiles[[p]]$FishLen_nLL_df$value - min(profiles[[p]]$FishLen_nLL_df$value),   type = "b", pch = 17, col = "blue", cex = 0.8, lty = 2)
    lines(seq(min_val[[j]], max_val[[j]], inc[[j]]), profiles[[p]]$FishIdx_nLL_df$value - min(profiles[[p]]$FishIdx_nLL_df$value),   type = "b", pch = 18, col = "green4", cex = 0.8, lty = 2)
    lines(seq(min_val[[j]], max_val[[j]], inc[[j]]), profiles[[p]]$rec_nLL_df$value - min(profiles[[p]]$rec_nLL_df$value),   type = "b", pch = 15, col = "orange", cex = 0.8, lty = 2)
    
    legend("topright", legend = c("Total", "Catch", "Length", "Index", "RecDevs"),
           col = c("black", "red", "blue", "green4", "orange"),
           pch = c(19, 16, 17, 18, 15), lty = c(1, 2, 2, 2, 2), cex = 0.8, bty = "n")
    
    graphics.off()
  }
}

# retrospective
{
  wd <- 3000
  ht <- 3000
  re <- 300
  png(paste0(outdir, "/retrospective.png"), width = wd, height = ht, res = re)
  par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))

  for (tp in unique(retro$Type)) {
    d <- retro[retro$Type == tp, ]
    if (tp == "Recruitment") d$value <- d$value / 1e6
    plot(NA, xlim = range(d$Year), ylim = c(0, max(d$value)),
      xlab = "Year", ylab = ifelse(tp == "Recruitment", "Age-0 recruits (Millions)", tp),
      main = paste("Retrospective:", tp))
    for (p in rev(sort(unique(d$peel))))
          lines(d$Year[d$peel == p], d$value[d$peel == p],
            col = ifelse(p == 0, "black", p + 1), lwd = ifelse(p == 0, 2.5, 1.5))
  }
graphics.off()
}
# Kobe plot
{
  SSB_rel <- plr$SSB / BH_RP$b_ref_pt
  F_rel <- plr$F / BH_RP$f_ref_pt
  xlim <- c(0, max(1.5, SSB_rel, na.rm = TRUE) * 1.05)
  ylim <- c(0, max(1.5, F_rel, na.rm = TRUE) * 1.05)

  png(file.path(outdir, "kobe_plot.png"), width = 2400, height = 2000, res = 300)
  plot(SSB_rel, F_rel, type = "n", xlim = xlim, ylim = ylim,
       xlab = expression(SSB/SSB[MSY]), ylab = expression(F/F[MSY]),
       main = paste(stk, "- Kobe plot"))
  rect(0, 0, 1, 1, col = adjustcolor("orange", alpha.f = 0.2), border = NA)
  rect(0, 1, 1, ylim[2], col = adjustcolor("red", alpha.f = 0.15), border = NA)
  rect(1, 0, xlim[2], 1, col = adjustcolor("green3", alpha.f = 0.18), border = NA)
  rect(1, 1, xlim[2], ylim[2], col = adjustcolor("gold", alpha.f = 0.2), border = NA)
  abline(v = 1, h = 1, lty = 2)
  lines(SSB_rel, F_rel, type = "o", pch = 16)
  text(SSB_rel[length(SSB_rel)], F_rel[length(F_rel)],
       labels = tail(dat$years, 1), pos = 4, cex = 0.8)
  graphics.off()
}

#### end ####
enTime <- Sys.time()
totalTime <- enTime-stTime

warning("End of ",stk, " assessment", " in ", print(round(totalTime,2)))

#### --- ####

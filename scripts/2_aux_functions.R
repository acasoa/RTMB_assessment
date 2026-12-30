# Adapted (2026) from SPoRC (Matthew Cheng et al.), GPL-3: https://github.com/chengmatt/SPoRC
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
      if(ricker){
        spr <- SBPR_F/SBPR_0
        Req <- R0*(1+log(spr)/(log(5*h)/0.8))/spr
      }else{
        Req <- R0*((4*h*SBPR_F)-(1-h)*SBPR_0)/((5*h-1)*SBPR_F)
      }
      Yield = sum(CAA*WAA)*Req/sex_ratio_f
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
      data_list$ricker <- isTRUE(data$rec == "RC")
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
                                                }, future.seed = TRUE, future.scheduling = Inf) %>% bind_rows()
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
                                                     }, future.seed = TRUE, future.scheduling = Inf)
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
                                               }, future.seed = TRUE, future.scheduling = Inf) %>% bind_rows()
      future::plan(future::sequential)
    })
  }
  return(retro_all)
}
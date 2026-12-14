#### 6 jitter analysis ####


starttime <- Sys.time()
set.seed(seed)
jit <- do_jitter1(data = dat, parameters = pars, mapping = mapping, random = random, 
           sd = sd, n_jitter = n_jitter, do_par = do_par, n_cores = n_cores)
endtime <- Sys.time(); runtime <- endtime-starttime; round(runtime,2)

# Refit from the best valid jitter only when it improves on the step-5 fit.
jit2 <- NULL
runtime_jitter2 <- NULL
set.seed(seed)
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
        sd = sd, n_jitter = n_jitter, do_par = do_par, n_cores = n_cores)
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
lo <- if(!is.null(input$M_lo)) input$M_lo else round(par$M*0.85, 2)
hi <- if(!is.null(input$M_hi)) input$M_hi else round(par$M*1.15, 2)

what <- c("M","h","logq","logR0"); min_val <- c(lo,0.5,pars$logq-0.5,pars$logR0-0.5); 
max_val <- c(hi,0.9,pars$logq+0.5,pars$logR0+0.5); inc <- c(0.01,0.05,0.1,0.1)

profiles <- list()
starttime <- Sys.time()
set.seed(seed)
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
                                                do_par = do_par,
                                                n_cores = n_cores
  )
}
endtime <- Sys.time(); runtime <- endtime-starttime; round(runtime,2)

saveRDS(list(profiles,runtime),paste0(outdir,"/likelihood_profiles.rds"))

#### 8 retrospective ####

starttime <- Sys.time()
set.seed(seed)
retro <- do_retrospective1(n_retro=n_retro, data=dat, parameters = pars, mapping = mapping, 
                           random = random,do_par = do_par, n_cores = n_cores)
endtime <- Sys.time(); runtime <- endtime-starttime; round(runtime,2)

unique(retro$peel) 
retro_diff <- as.data.frame(SPoRC::get_retrospective_relative_difference(retro))

mohns_rho <- retro_diff |> filter(peel > 0, peel == (max(Year) - Year)) |>
  group_by(Type, Region) |> summarize(rho = mean(rd))

saveRDS(list(retro,retro_diff, mohns_rho, runtime), paste0(outdir,"/retrospective.rds"))

saveRDS(list(
  stk = stk, dat = dat, pars = pars, mapping = mapping, random = random,
  fit = fit, plr = plr, plr_se = plr_se,
  BH_RP = BH_RP, SPR_RP = SPR_RP,
  jit = jit,
  profiles = profiles,
  prof_cfg = list(what = what, min_val = min_val, max_val = max_val, inc = inc),
  retro = retro, retro_diff = retro_diff, mohns_rho = mohns_rho
), file.path(outdir, "results_all.rds"))

##
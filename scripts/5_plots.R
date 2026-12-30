#library(RTMB); library(dplyr); library(scales)

#stk <- "Ocyurus_chrysurus"                       # estoque a plotar
#outdir <- file.path(getwd(), "outputs", stk)

#res <- readRDS(file.path(outdir, "results_all.rds"))
#list2env(res, envir = globalenv())               # recria dat, plr, jit, profiles...
#what <- prof_cfg$what; min_val <- prof_cfg$min_val
#max_val <- prof_cfg$max_val; inc <- prof_cfg$inc

#source("scripts/5_plots.R")

### 2 exploratory analysis ####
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
    plot(dat$length.bins, dat$length.obs[i, ],names.arg = as.numeric(colnames(dat$length.obs)),col = "grey70",
         border = "white",main = dat$length.yrs[i],xlab = "Length (cm)",ylab = "Frequency",cex.names = 0.6,
         cex.axis = 0.7,las = 2, type = "l", lwd=2, bty="n")
    
}
graphics.off()
}
##


### 9 plots ####

# 4 panel catch, index fit, lengths fit and selectivity
if(exists("fit")==TRUE){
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
                                 *rowSums(dat$length.obs))/sum(rowSums(dat$length.obs))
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
    wt <- plogis(20 * (Lseq - as.numeric(plr$peak))/(1 + abs(Lseq - as.numeric(plr$peak))))
    Sa <- (1-wt)*exp(-0.5*((Lseq-as.numeric(plr$peak))/as.numeric(plr$ascWid))^2) + 
    wt*exp(-0.5*((Lseq-as.numeric(plr$peak))/1e4)^2)
    #Sa <- 1 / (1 + exp(-log(19) * (Lseq - plr$SL50) / (plr$SL95 - plr$SL50)))
  }
  
  plot(Lseq, Sa, xlab = "Length (cm)", ylab = "Selectivity", 
       main = paste("Selectivity Curve (", dat$selex, ")", sep = ""),
       type = "l", lwd = 2.5, col = "darkblue")
  
  graphics.off()
}

# 2 panel catch residuals and index residuals
if(exists("fit")==TRUE){ 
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
if(exists("fit")==TRUE){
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
       ylim = c(0,ifelse(as.numeric(number(max(plr$Bratio + 1.96 * plr_se$Bratio),0.1))<1,1,
         as.numeric(number(max(plr$Bratio + 1.96 * plr_se$Bratio),0.1)))), pch=20,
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
       xlab = "Year", ylab = "Recruits (Millions)", main = "Recruitment")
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
if(exists("jit")==TRUE){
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
if(exists("profiles")==TRUE){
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
if(exists("retro")==TRUE){
  wd <- 3000
  ht <- 3000
  re <- 300
  png(paste0(outdir, "/retrospective.png"), width = wd, height = ht, res = re)
  par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))

  for (tp in unique(retro$Type)) {
    d <- retro[retro$Type == tp, ]
    if (tp == "Recruitment") d$value <- d$value / 1e6
    plot(NA, xlim = range(d$Year), ylim = c(0, max(d$value)),
      xlab = "Year", ylab = ifelse(tp == "Recruitment", "Recruits (Millions)", tp),
      main = paste("Retrospective:", tp))
    for (p in rev(sort(unique(d$peel))))
          lines(d$Year[d$peel == p], d$value[d$peel == p],
            col = ifelse(p == 0, "black", p + 1), lwd = ifelse(p == 0, 2.5, 1.5))
  }
graphics.off()
}
# Kobe plot
if(exists("fit")==TRUE){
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

#
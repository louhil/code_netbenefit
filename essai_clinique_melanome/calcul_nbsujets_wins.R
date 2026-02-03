library(dplyr)
library(purrr)
library(WR)
library(WINS)

# simuler un bras
simuler_bras = function(n, surv, tox_vec, censure) {
  lambda = -log(surv)/24
  df = data.frame(
    Y1 = rexp(n, rate = lambda),
    delta1 = numeric(n)
  )
  df$delta1 = as.integer(df$Y1 <= censure)
  df$Y1 = pmin(df$Y1, censure)
  
  for (i in seq_along(tox_vec)) {
    df[[paste0("Y", i+1)]] = rbinom(n, 1, tox_vec[i])
  }
  
  df
}

# générer l'essai complet
generer_essai = function(surv_C, surv_T, tox_C, tox_T, n_per_arm, censure) {
  C = simuler_bras(n_per_arm, surv_C, tox_C, censure)
  T = simuler_bras(n_per_arm, surv_T, tox_T, censure)
  C$treatment = 0
  T$treatment = 1
  rbind(C, T)
}

# fct pour extraire p-values
extract_wins_pvals = function(txt) {
  lines = unlist(strsplit(txt, "\n"))
  
  get_p = function(block_name) {
    idx = grep(paste0("^\\s*", block_name), lines)
    if (length(idx) == 0) return(NA_real_)
    for (i in seq(idx+1, min(idx+10, length(lines)))) {
      if (grepl("p-value is:", lines[i])) {
        val = sub(".*p-value is:\\s*", "", lines[i])
        return(as.numeric(val))
      }
    }
    return(NA_real_)
  }
  
  list(
    p_wr  = get_p("Win Ratio"),
    p_nb  = get_p("Net Benefit"),
    p_wo  = get_p("Win Odds")
  )
}
estimer_puissance = function(nsim = 500, n_per_arm = 150,
                              surv_C, surv_T, tox_C, tox_T, censure = 39,
                              alpha = 0.05) {
  
  pb = txtProgressBar(min = 0, max = nsim, style = 3)
  res = vector("list", nsim)
  
  for (i in 1:nsim) {
    dat = generer_essai(surv_C, surv_T, tox_C, tox_T, n_per_arm, censure)
    
    stat = tryCatch({
      res_tmp = win.stat(
        data = dat,
        ep_type = c("tte", "binary", "binary", "binary", "binary"),
        np_direction = c("larger", "smaller", "smaller", "smaller", "smaller"),
        arm.name = c(1, 0),
        priority = 1:5,
        method = "unadjusted",
        pvalue = "two-sided",
        summary.print = FALSE
      )
      
      nb = res_tmp$Win_statistic$Net_Benefit["NB"]
      wr = res_tmp$Win_statistic$Win_Ratio["WR"]
      wo = res_tmp$Win_statistic$Win_Odds["WO"]
      
      p_nb = res_tmp$p_value$pvalue_NB
      p_wr = res_tmp$p_value$pvalue_WR
      p_wo = res_tmp$p_value$pvalue_WO
      
      prop_crit1 = res_tmp$summary_ep$Trt_Endpoint1$Proportion + res_tmp$summary_ep$Con_Endpoint1$Proportion
      prop_crit2 = res_tmp$summary_ep$Trt_Endpoint2$Proportion + res_tmp$summary_ep$Con_Endpoint2$Proportion
      prop_crit3 = res_tmp$summary_ep$Trt_Endpoint3$Proportion + res_tmp$summary_ep$Con_Endpoint3$Proportion
      prop_crit4 = res_tmp$summary_ep$Trt_Endpoint4$Proportion + res_tmp$summary_ep$Con_Endpoint4$Proportion
      prop_crit5 = res_tmp$summary_ep$Trt_Endpoint5$Proportion + res_tmp$summary_ep$Con_Endpoint5$Proportion
      prop_NC = 1 - prop_crit1 - prop_crit5 - prop_crit2 - prop_crit3 - prop_crit4
      
      list(nb = nb, wr = wr, wo = wo,
           p_nb = p_nb, p_wr = p_wr, p_wo = p_wo,
           prop_crit1 = prop_crit1, prop_crit2 = prop_crit2,
           prop_crit3 = prop_crit3, prop_crit4 = prop_crit4,
           prop_crit5 = prop_crit5, prop_NC = prop_NC, success = TRUE)
      
    }, error = function(e) {
      list(nb = NA, wr = NA, wo = NA,
           p_nb = NA, p_wr = NA, p_wo = NA,
           prop_cri1 = NA, prop_cri2 = NA, prop_cri3 = NA,
           prop_cri4 = NA, prop_cri5 = NA, prop_NC = NA, success = FALSE)
    })
    
    res[[i]] = stat
    setTxtProgressBar(pb, i)
  }
  
  close(pb)
  
  res_df = do.call(rbind, lapply(res, function(x) {
    data.frame(nb = x$nb, wr = x$wr, wo = x$wo,
               p_nb = x$p_nb, p_wr = x$p_wr, p_wo = x$p_wo,
               prop_crit1 = x$prop_crit1, prop_crit2 = x$prop_crit2,
               prop_crit3 = x$prop_crit3, prop_crit4 = x$prop_crit4,
               prop_crit5 = x$prop_crit5, prop_NC = x$prop_NC)
  }))
  

  puissance_nb = mean(res_df$p_nb < alpha, na.rm = TRUE)
  puissance_wr = mean(res_df$p_wr < alpha, na.rm = TRUE)
  puissance_wo = mean(res_df$p_wo < alpha, na.rm = TRUE)
  
  median_nb = median(res_df$nb, na.rm = TRUE)
  median_wr = median(res_df$wr, na.rm = TRUE)
  median_wo = median(res_df$wo, na.rm = TRUE)
  
  moy_crit1 = mean(res_df$prop_crit1, na.rm = TRUE)
  moy_crit2 = mean(res_df$prop_crit2, na.rm = TRUE)
  moy_crit3 = mean(res_df$prop_crit3, na.rm = TRUE)
  moy_crit4 = mean(res_df$prop_crit4, na.rm = TRUE)
  moy_crit5 = mean(res_df$prop_crit5, na.rm = TRUE)
  moy_NC = mean(res_df$prop_NC, na.rm = TRUE)
  
  list(
    power_nb = puissance_nb,
    power_wr = puissance_wr,
    power_wo = puissance_wo,
    median_nb = median_nb,
    median_wr = median_wr,
    median_wo = median_wo,
    moy_crit1 = moy_crit1,
    moy_crit2 = moy_crit2,
    moy_crit3 = moy_crit3,
    moy_crit4 = moy_crit4,
    moy_crit5 = moy_crit5,
    moy_NC = moy_NC,
    results = res_df,
    n_per_arm = n_per_arm,
    nsim = nsim
  )
}



afficher_resultats = function(res) {
  cat(sprintf("Nombre de simulations: %d\n", res$nsim))
  cat(sprintf("Taille par bras: %d (Total: %d)\n", res$n_per_arm, res$n_per_arm * 2))
  cat("\n--- PUISSANCE (alpha = 0.05) ---\n")
  cat(sprintf("  Net Benefit: %.1f%%\n", res$power_nb * 100))
  cat(sprintf("  Win Ratio:   %.1f%%\n", res$power_wr * 100))
  cat(sprintf("  Win Odds:    %.1f%%\n", res$power_wo * 100))
  cat("\n--- VALEURS MÉDIANES ---\n")
  cat(sprintf("  Net Benefit: %.4f\n", res$median_nb))
  cat(sprintf("  Win Ratio:   %.4f\n", res$median_wr))
  cat(sprintf("  Win Odds:    %.4f\n", res$median_wo))
  cat("\n--- PAIRES CLASSEES PAR CRITERES ---\n")
  cat(sprintf(" paires non classées : %.4f\n", res$moy_NC))
  cat(sprintf(" paires classées critère 1 : %.4f\n", res$moy_crit1))
  cat(sprintf(" paires classées critère 2 : %.4f\n", res$moy_crit2))
  cat(sprintf(" paires classées critère 3 : %.4f\n", res$moy_crit3))
  cat(sprintf(" paires classées critère 4 : %.4f\n", res$moy_crit4))
  cat(sprintf(" paires classées critère 5 : %.4f\n", res$moy_crit5))
}

res_complet = estimer_puissance(
  nsim = 1000,
  n_per_arm = 150,
  surv_C = 0.82,
  surv_T = 0.78,
  tox_C = c(0.061, 0.085, 0.297, 0.307),
  tox_T = c(0.024, 0.03, 0.147, 0.099),
  censure = 39
)


afficher_resultats(res_complet)
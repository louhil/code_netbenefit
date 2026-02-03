library(BuyseTest)
library(survival)
library(survminer)
library(future)
library(furrr)
library(dplyr)
library(tidyr)
library(purrr)
library(progress)

n = 579 # nb de patients par bras
censure = 39 # durée de suivi
nsim = 1000 # nb de simulations
alpha = 0.05 # risque de première espèce
OR = 1 # corrélation entre les deux critères de toxicité

set.seed(2)


# fonction pour générer tox corrélées
generate_corr_binary_pair = function(n, p1, p2, OR = 1) {
  
  lower = max(0, p1 + p2 - 1)
  upper = min(p1, p2)
  
  # cas indépendance
  if (abs(OR - 1) < 1e-8) {
    p11 = p1 * p2
  } else {
    
    f = function(p11) {
      p10 = p1 - p11
      p01 = p2 - p11
      p00 = 1 - p1 - p2 + p11
      
      (p11 * p00) / (p10 * p01) - OR
    }
    
    f_lower = f(lower + 1e-10)
    f_upper = f(upper - 1e-10)
    
    if (f_lower * f_upper > 0) {
      stop("OR impossible")
    }
    
    p11 = uniroot(
      f,
      interval = c(lower + 1e-10, upper - 1e-10)
    )$root
  }
  
  # probabilités jointes
  p10 = p1 - p11
  p01 = p2 - p11
  p00 = 1 - (p11 + p10 + p01)
  
  probs = c(p00 = p00, p10 = p10, p01 = p01, p11 = p11)
  
  if (any(probs < -1e-12)) {
    stop("Probabilités jointes négatives")
  }
  
  probs[probs < 0] = 0
  probs = probs / sum(probs)
  
  cats = sample(names(probs), size = n, replace = TRUE, prob = probs)
  tox1 = as.integer(cats %in% c("p10", "p11"))
  tox2 = as.integer(cats %in% c("p01", "p11"))
  
  data.frame(tox1 = tox1, tox2 = tox2)
}



# simulation d'un bras avec une loi exponentielle pour la PFS
simuler_bras = function(n, surv, tox_vec, censure) {
  p1 = tox_vec[1]
  p2 = tox_vec[2]
  lambda = -log(surv) / 24 # on a le taux de DFS à 2 ans
  df = data.frame(PFS = rexp(n, rate = lambda))
  df$status_PFS = as.integer(df$PFS <= censure)
  df$PFS = pmin(df$PFS, censure)
  
  pair = generate_corr_binary_pair(n = n, p1 = p1, p2 = p2, OR = OR)
  df$tox1 = pair$tox1
  df$tox2 = pair$tox2
  df
}

# generer l'essai complet
generer_essai = function(surv_C, surv_T, tox_C, tox_T, n, censure) {
  C = simuler_bras(n, surv_C, tox_C, censure)
  T = simuler_bras(n, surv_T, tox_T, censure)
  C$treatment = 0
  T$treatment = 1
  rbind(C, T)
}

# test Buyse pour DFS + 2 toxicités
test_buyse = function(df) {
  tryCatch({
    crits = c("PFS")
    for(i in 1:2) crits <- c(crits, paste0("tox", i))
    # seuil cliniquement pertinent : changer threshold
    formula_str = paste0("treatment ~ tte(PFS, status_PFS, threshold = 3, operator = '>0')")
    for(i in 1:2) formula_str = paste0(formula_str, " + bin(", crits[i+1], ", operator = '<0')")
    
    formula_bt = as.formula(formula_str)
    
    res = BuyseTest(
      formula_bt,
      data = df,
      scoring.rule = "Peron",
      cpus = 1,
      keep.pairScore = TRUE
    )
    
    summary_p = summary(res, type = "p.value")
    summary_d = summary(res, type = "Delta")
    
    pval  = as.numeric(summary_p$p.value[3])
    delta = as.numeric(summary_d$Delta[3])
    
    pairs_scores = getPairScore(res)
    
    df0 = pairs_scores$PFS
    pct0 = sum(df0$favorable > 0 | df0$unfavorable > 0) / (n * n)
    
    df1 = pairs_scores$tox1
    pct1 = sum(df1$favorable > 0 | df1$unfavorable > 0) / (n * n)
    
    df2 = pairs_scores$tox2
    pct2 = sum(df2$favorable > 0 | df2$unfavorable > 0) / (n * n)
    
    pct5 = 1-pct2-pct1-pct0
    
    tibble(
      delta = delta,
      pval = pval,
      pct0 = pct0,
      pct1 = pct1,
      pct2 = pct2,
      pct5 = pct5
    )
    
  }, error = function(e) {
    tibble(delta = NA, pval = NA, pct0 = NA, pct1 = NA, pct2 = NA, pct5 = NA)
  })
}


# bras contrôle
surv_C = 0.82
tox_C = c(0.30, 0.31)

# bras traitement
surv_T_vec = c(0.78)
tox_T_vec = list(c(0.15, 0.10))

scenarios = expand.grid(
  surv_T = surv_T_vec,
  tox_T_idx = seq_along(tox_T_vec),
  stringsAsFactors = FALSE
) %>%
  mutate(id_scenario = 1:n())

# pour paralleliser les calculs
plan(multisession, workers = 12)
options(future.global.maxSize = +Inf)

resultats = scenarios %>%
  mutate(
    sim = future_map(id_scenario, function(i) {
      tox_T = tox_T_vec[[scenarios$tox_T_idx[i]]]
      map_dfr(1:nsim, function(k) {
        if (k %% 100 == 0) {
          message(sprintf("Scenario %d : simulation %d / %d", i, k, nsim))
        }
        
        df = generer_essai(surv_C, surv_T_vec[i], tox_C, tox_T, n, censure)
        pct_cens = mean(df$status_PFS == 0)
        res = test_buyse(df)
        res$pct_patients_censures = pct_cens
        res
      })
    }, .options = furrr_options(seed = TRUE))
  )

resultats_final = resultats %>%
  mutate(
    delta_moyen = map_dbl(sim, ~ mean(.x$delta, na.rm = TRUE)),
    pct_test_accepte = map_dbl(sim, ~ mean(.x$pval < alpha, na.rm = TRUE)),
    pct_paires_NC = map_dbl(sim, ~ mean(.x$pct5, na.rm = TRUE)),
    pct_paires_classées_PFS = map_dbl(sim, ~ mean(.x$pct0, na.rm = TRUE)),
    pct_paires_classées_tox1 = map_dbl(sim, ~ mean(.x$pct1, na.rm = TRUE)),
    pct_paires_classées_tox2 = map_dbl(sim, ~ mean(.x$pct2, na.rm = TRUE)),
    pct_patients_censures = map_dbl(sim, ~ mean(.x$pct_patients_censures, na.rm = TRUE))
  )

library(ggplot2)
library(dplyr)
library(ggtext)

res_scenario = resultats$sim[[1]]

delta_moyen = mean(res_scenario$delta, na.rm = TRUE)
pct_test_accepte = mean(res_scenario$pval < alpha & res_scenario$delta > 0, na.rm = TRUE)*100
pct_paires_NC = mean(res_scenario$pct5, na.rm = TRUE)*100
pct_paires_classees_PFS = mean(res_scenario$pct0, na.rm = TRUE)*100
pct_paires_classees_tox1 = mean(res_scenario$pct1, na.rm = TRUE)*100
pct_paires_classees_tox2 = mean(res_scenario$pct2, na.rm = TRUE)*100
pct_patients_censures = mean(res_scenario$pct_patients_censures, na.rm = TRUE)*100

res_scenario = res_scenario %>%
  mutate(
    rejet_H0 = if_else(pval < alpha, "H0 rejetée", "H0 non rejetée")
  )

subtitle_text = sprintf(
  "delta moyen : %.4f%%\n%% tests où H0 est rejeté : %.1f%%\n%% paires non classées : %.1f%%\n%% paires classées PFS : %.1f%%\n%% paires classées tox1 : %.1f%%\n%% paires classées tox2 : %.1f%%\n%% paires censurées : %.1f%% ",
  delta_moyen,
  pct_test_accepte,
  pct_paires_NC,
  pct_paires_classees_PFS,
  pct_paires_classees_tox1,
  pct_paires_classees_tox2,
  pct_patients_censures
)

ggplot(res_scenario, aes(x = delta, fill = rejet_H0)) +
  geom_histogram(bins = 40, color = "white", alpha = 0.9, position = "identity") +
  geom_vline(xintercept = 0, color = "black", linetype = "dashed", linewidth = 1) +
  scale_fill_manual(
    values = c("H0 rejetée" = "firebrick", "H0 non rejetée" = "grey70")
  ) +
  labs(
    title = "Distribution du bénéfice net (Δ Buyse)",
    subtitle = subtitle_text,
    x = "Δ (Buyse Test)",
    y = "Fréquence",
    fill = ""
  ) +
  theme_minimal(base_size = 13)



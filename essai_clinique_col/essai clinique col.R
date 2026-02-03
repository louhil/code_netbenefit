# Nombre de simulations où test accepté alors que trop délétère pour critère 1

library(BuyseTest)
library(survival)
library(survminer)
library(future)
library(furrr)
library(dplyr)
library(tidyr)
library(purrr)
library(progress)

n = 408 # nb de patients par bras
censure = 78 # date de point
nsim = 1000 # nb de simulations
alpha = 0.05 # risque de première espèce

set.seed(123)

# 2 critères PFS et tox

# bras controle : taux de survie sans maladie à 3 ans : 98 % (suit une loi exp)
#                 taux de morbidité lymphatique à 12 mois : 35 % (variable binaire)

# bras traitement : taux de survie sans maladie à 3 ans : 93 %, 90 %, 85 %
#                   taux de morbidité lymphatique à 12 mois : 30 %, 25 %, 22%, 20 %


# simulation d'un bras avec une loi exponentielle pour la PFS
simuler_bras = function(n, surv, tox, censure) {
  # calcul du paramètre lambda pour DFS
  lambda = -log(surv)/36
  
  # toxicité (binaire) selon la proba
  tox = rbinom(n, 1, tox)
  
  # modèle de Cox avec hazard multiplicatif constant
  
  # on simule temps PFS selon hazard conditionnel
  PFS_av = rexp(n, rate = lambda)
  status_PFS = as.integer(PFS_av <= censure)  # événement observé initial
  PFS = pmin(PFS_av, censure)
  
  # ajout d'une censure aléatoire sur 10% des patients
  n_cens = round(n * 0.1)
  if(n_cens > 0) {
    cens_ids = sample(1:n, n_cens)
    PFS_cens = runif(n_cens, min = 0, max = censure)
    # mettre à jour PFS et status_PFS
    PFS[cens_ids] = pmin(PFS[cens_ids], PFS_cens)
    status_PFS[cens_ids] = as.integer(PFS_av[cens_ids] <= PFS[cens_ids])
  }
  
  data.frame(PFS, status_PFS, tox)
}

# essai complet
generer_essai = function(surv_C, surv_T, tox_C, tox_T, n, censure) {
  C = simuler_bras(n, surv_C, tox_C, censure)
  T = simuler_bras(n, surv_T, tox_T, censure)
  C$treatment = 0
  T$treatment = 1
  rbind(C, T)
}


# test Buyse

test_buyse = function(df) {
  tryCatch({
    res = BuyseTest(
      treatment ~ tte(PFS, status_PFS, threshold = 0, operator = ">0") + # valeur du threshold
        bin(tox, operator = "<0"),
      data = df,
      scoring.rule = "Peron",
      cpus = 1,
      keep.pairScore = TRUE
    )
    summary_p = summary(res, type = "p.value")
    summary_d = summary(res, type = "Delta")
    
    pval  = as.numeric(summary_p$p.value[2])
    delta = as.numeric(summary_d$Delta[2])
    
    pairs_score = getPairScore(res)
    
    out1 = pairs_score[[1]]
    out2 = pairs_score[[2]]
    
    pairs_cat = full_join(out1, out2, by = c("index.0", "index.1"), suffix = c("_1","_2")) %>%
      mutate(
        favorable_1 = replace_na(favorable_1, 0),
        unfavorable_1 = replace_na(unfavorable_1, 0),
        favorable_2 = replace_na(favorable_2, 0),
        unfavorable_2 = replace_na(unfavorable_2, 0),
        category = case_when(
          (favorable_1 + unfavorable_1) > 0 ~ 1,   # classé au critère 1 (PFS)
          (favorable_2 + unfavorable_2) > 0 ~ 2,   # classé au critère 2 (tox)
          TRUE ~ 0                                 # jamais classé
        )
      )
    
    pct0 = mean(pairs_cat$category == 0)
    pct1 = mean(pairs_cat$category == 1)
    pct2 = mean(pairs_cat$category == 2)
    
    tibble(delta = delta, 
           pval = pval,
           pct0 = pct0,
           pct1 = pct1,
           pct2 = pct2)
  }, error = function(e) { tibble(pval = NA, delta = NA, pct0 = NA, pct1 = NA, pct2 = NA) })
}


# bras contrôle
surv_C = 0.98
tox_C = 0.35

# bras traitement
surv_T_vec = c(0.98)
tox_T_vec = c(0.22)

scenarios = expand.grid(
  surv_T = surv_T_vec,
  tox_T = tox_T_vec,
  stringsAsFactors = FALSE
) %>%
  mutate(id_scenario = 1:n())


# parallelisation 
plan(multisession, workers = 10)
options(future.global.maxSize = +Inf)

resultats = scenarios %>%
  mutate(
    beta_tox = beta_tox,
    sim = future_map(id_scenario, function(i) {
      surv_T = surv_T_vec[(i - 1) %/% length(tox_T_vec) + 1]
      tox_T = tox_T_vec[(i - 1) %% length(tox_T_vec) + 1]
      
      map_dfr(1:nsim, \(k) {
        df = generer_essai(surv_C, surv_T, tox_C, tox_T, n, censure)
        pct_cens = mean(df$status_PFS == 0)   # proportion de patients censurés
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
    pct_paires_NC = map_dbl(sim, ~ mean(.x$pct0, na.rm = TRUE)),
    pct_paires_classées_PFS = map_dbl(sim, ~ mean(.x$pct1, na.rm = TRUE)),
    pct_paires_classées_tox = map_dbl(sim, ~ mean(.x$pct2, na.rm = TRUE)),
    pct_patients_censures = map_dbl(sim, ~ mean(.x$pct_patients_censures, na.rm = TRUE))
    
  ) %>%
  dplyr::select(surv_T, tox_T, delta_moyen, pct_test_accepte, pct_patients_censures, pct_paires_NC, pct_paires_classées_PFS, pct_paires_classées_tox)

#library(DT)
#DT::datatable(resultats_final, options = list(pageLength = 12))

library(dplyr)
library(ggplot2)

# extraction des résultats individuels pour le scénario
res_scenario = resultats$sim[[1]]
pct_test_accepte = mean(res_scenario$pval < alpha & res_scenario$delta > 0, na.rm = TRUE) * 100
pct_paires_NC = mean(res_scenario$pct0, na.rm = TRUE)*100
pct_paires_classees_PFS = mean(res_scenario$pct1, na.rm = TRUE)*100
pct_paires_classees_tox = mean(res_scenario$pct2, na.rm = TRUE)*100
pct_patients_censures = mean(res_scenario$pct_patients_censures, na.rm = TRUE)*100

res_scenario <- res_scenario %>%
  mutate(
    rejet_H0 = if_else(pval < alpha, "H0 rejetée", "H0 non rejetée")
  )

subtitle_text <- sprintf(
  "%% tests où (H0) est rejeté : %.1f%%\n%% paires non classées : %.1f%%\n%% paires classées PFS : %.1f%%\n%% paires classées tox : %.1f%%\n%% patients censurés : %.1f%%",
  pct_test_accepte,
  pct_paires_NC,
  pct_paires_classees_PFS,
  pct_paires_classees_tox,
  pct_patients_censures
)


ggplot(res_scenario, aes(x = delta, fill = rejet_H0)) +
  geom_histogram(bins = 40, color = "white", alpha = 0.9, position = "identity") +
  geom_vline(xintercept = 0, color = "black", linetype = "dashed", linewidth = 1) +
  scale_fill_manual(
    values = c("H0 rejetée" = "firebrick", "H0 non rejetée" = "grey70")
  ) +
  labs(
    title = "Distribution du bénéfice net ",
    subtitle = subtitle_text,
    x = "Δ (Buyse Test)",
    y = "Fréquence",
    fill = ""
  ) +
  theme_minimal(base_size = 13)

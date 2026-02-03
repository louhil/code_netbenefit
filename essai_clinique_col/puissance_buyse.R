library(BuyseTest)
library(pbapply)

set.seed(2)


n = 408 # nombre de patients par bras
censure = 78
alpha = 0.025

surv_C = 0.98
tox_C = 0.35
surv_T = 0.98
tox_T = 0.22
beta_tox = 0


simuler_bras = function(n, surv, tox, censure, beta_tox = 0) {
  lambda = -log(surv) / 36
  tox_bin = rbinom(n, 1, tox)
  lambda_i = lambda * exp(beta_tox * tox_bin)
  
  PFS_av = rexp(n, rate = lambda_i)
  status_PFS = as.integer(PFS_av <= censure)
  PFS = pmin(PFS_av, censure)
  
  data.frame(PFS, status_PFS, tox = tox_bin)
}


simuler_essai = function(n.C, n.T) {
  C = simuler_bras(n.C, surv_C, tox_C, censure)
  C$treatment = 0
  T = simuler_bras(n.T, surv_T, tox_T, censure)
  T$treatment = 1
  rbind(C, T)
}

# Formule BuyseTest
formule = treatment ~ tte(PFS, status_PFS, threshold = 0, operator = ">0") +
  bin(tox, operator = "<0")

# Estimation de la puissance
res_power = powerBuyseTest(
  formula = formule,
  sim = simuler_essai,
  sample.size = c(n, n),
  n.rep = 1000,      # nombre de simulations
  null = c(netBenefit = 0)
)

summary(res_power)
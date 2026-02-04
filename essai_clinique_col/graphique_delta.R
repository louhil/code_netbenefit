# permet de tracer la surface du bénéfice net pour une grille de DFS/tox du bras
# expérimental

library(BuyseTest)
library(survival)
library(plotly)
library(future)
library(furrr)

set.seed(1)
n = 408 # nb de patients par bras
n_rep = 1000 # nb de simulations pour chaque scénario

hr_seq = seq(1, 3.6, length.out = 20)
tox_seq = seq(0.15, 0.35, length.out = 20)
param_grid = expand.grid(hr = hr_seq, tox = tox_seq)

# fonction d'une seule simulation
simulate_bn_once = function(hr, tox_rate) {
  lambda_c = -log(0.98) / 36
  lambda_t = lambda_c * hr
  
  PFS_C = rexp(n, rate = lambda_c)
  PFS_T = rexp(n, rate = lambda_t)
  
  censure = 78
  status_c = as.numeric(PFS_C <= censure)
  status_t = as.numeric(PFS_T <= censure)
  PFS_C = pmin(PFS_C, censure)
  PFS_T = pmin(PFS_T, censure)
  
  tox_C = rbinom(n, 1, 0.35)
  tox_T = rbinom(n, 1, tox_rate)
  
  df = data.frame(
    PFS = c(PFS_C, PFS_T),
    status = c(status_c, status_t),
    tox = c(tox_C, tox_T),
    treatment = rep(c("Controle", "Traitement"), each = n)
  )
  
  res = BuyseTest(
    treatment ~ tte(PFS, status, threshold = 0, operator = ">0") +
      bin(tox, operator = "<0"),
    data = df,
    scoring.rule = "Gehan"
  )
  summary_d = summary(res, type = "Delta")
  delta = as.numeric(summary_d$Delta[2])
  return(delta)
}

# fonction pour moyenne
simulate_bn_mean = function(hr, tox_rate) {
  deltas = replicate(n_rep, simulate_bn_once(hr, tox_rate))
  mean(deltas, na.rm = TRUE)
}

# parallélisation
plan(multisession, workers = 12)
options(future.global.maxSize = +Inf)

bn_values = future_pmap_dbl(
  list(param_grid$hr, param_grid$tox),
  simulate_bn_mean,
  .options = furrr_options(seed = TRUE)
)

bn_matrix = matrix(bn_values, nrow = length(hr_seq), ncol = length(tox_seq))


fig = plot_ly(
  x = hr_seq,
  y = tox_seq,
  z = bn_matrix
) %>%
  add_surface(colorscale = "Viridis") %>%
  add_surface(
    z = matrix(0, nrow = length(hr_seq), ncol = length(tox_seq)),
    showscale = FALSE,
    opacity = 0.5,
    surfacecolor = matrix(0, nrow = length(hr_seq), ncol = length(tox_seq)),
    colorscale = list(c(0, "red"), c(1, "red")),
    name = "Δ = 0"
  ) %>%
  layout(
    scene = list(
      xaxis = list(title = "HR (PFS)"),
      yaxis = list(title = "Toxicité traitement"),
      zaxis = list(title = "Bénéfice net (Δ)")
    )
  )

fig

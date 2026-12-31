library(lmtest)
library(doParallel)
library(parallel)
library(sandwich)
library(ggplot2)

#function run used in report, needs cluster_runner from Simulation_function.R

n_sim <- 5000
b_boot <- 500
n_length <- 1000

wn_run <- cluster_runner(
  tstype = "WN",
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = n_length,
  B_BOOT = b_boot
)

wn_params <- c(2, 10)
wnheavy_run <- cluster_runner(
  tstype = "WNheavy",
  tsparams = wn_params,
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = n_length,
  B_BOOT = b_boot
)

wntwo_params <- c(0.1, 3)
wntwo_run <- cluster_runner(
  tstype = "WNTWO",
  tsparams = wntwo_params,
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = n_length,
  B_BOOT = b_boot
)

wntwo_params <- c(0.1, 2, 10, 3)
wntwoheavy_run <- cluster_runner(
  tstype = "WNTWOheavy",
  tsparams = wntwo_params,
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = n_length,
  B_BOOT = b_boot
)

garch_params <- c(0.1, 0.2, 0.7, 0.6, 0.4, 0.5, 3)
garch_run <- cluster_runner(
  tstype = "GARCH",
  tsparams = garch_params,
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = n_length,
  B_BOOT = b_boot
)

garch_params <- c(0.1, 0.2, 0.7, 0.6, 0.4, 0.5, 2.1, 10, 3)
garchheavy_run <- cluster_runner(
  tstype = "GARCHheavy",
  tsparams = garch_params,
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = n_length,
  B_BOOT = b_boot
)

ma_params <- c(0.5, 0.5, 0.1, 3)
ma_run <- cluster_runner(
  tstype = "MA",
  tsparams = ma_params,
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = n_length,
  B_BOOT = b_boot
)

ma_params <- c(0.5, 0.5, 2, 10, 0.1, 3)
maheavy_run <- cluster_runner(
  tstype = "MAheavy",
  tsparams = ma_params,
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = n_length,
  B_BOOT = b_boot
)

var_params <- c(0.5, 0.5, 0.1, 3)
var_run <- cluster_runner(
  tstype = "VAR",
  tsparams = var_params,
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = n_length,
  B_BOOT = b_boot
)

var_params <- c(0.5, 0.5, 2, 10, 0.1, 3)
varheavy_run <- cluster_runner(
  tstype = "VARheavy",
  tsparams = var_params,
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = n_length,
  B_BOOT = b_boot
)

osc_params <- c(0.97, 0.97, 4, 7, 1.5, 0.8, 6)
osc_run <- cluster_runner(
  tstype = "OSC",
  tsparams = osc_params,
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = 100,
  B_BOOT = b_boot
)

osc_params <- c(0.97, 0.97, 4, 7, 1.5, 2.1, 10, 0.8, 6)
oscheavy_run <- cluster_runner(
  tstype = "OSCheavy",
  tsparams = osc_params,
  MBB_TEST = T,
  N_SIM = n_sim,
  N_LENGTH = 100,
  B_BOOT = b_boot
)

runs <- list(WN = wn_run, WNheavy = wnheavy_run,
             WNTWO = wntwo_run, WNTWOheavy = wntwoheavy_run,
             VAR = var_run, VARheavy = varheavy_run,
             MA = ma_run, MAheavy = maheavy_run,
             GARCH = garch_run, GARCHheavy = garchheavy_run,
             OSC = osc_run, OSCheavy = oscheavy_run)

dir_labs <- c(xy = "X → Y", yx = "Y → X")
test_lab <- c(smbb = "Shifted MBB",
              smbbraw = "Naive shifted MBB",
              mbb = "MBB")
LAG_KEEP <- NULL
saveRDS(runs, file = "pleasework" )
f_dens <- function(run, test, dd, lag_keep = NULL, q, n_pts) {
  nm   <- paste0(dd, "_", test)
  lags <- vapply(run$results, `[[`, numeric(1), "lag")
  if (is.null(lag_keep)) lag_keep <- as.numeric(names(which.max(table(lags))))
  keep <- run$results[lags == lag_keep]
  obs  <- vapply(keep, function(r) r[[nm]]$obs, numeric(1))
  boot <- unlist(lapply(keep, function(r) r[[nm]]$boot))
  hi   <- quantile(c(obs, boot), q)
  d_b  <- density(boot, from = 0, to = hi, n = n_pts)
  d_o  <- density(obs,  from = 0, to = hi, n = n_pts)
  data.frame(F = c(d_b$x, d_o$x), dens = c(d_b$y, d_o$y),
             statistic = rep(c("bootstrap", "observed"), each = n_pts),
             direction = unname(dir_labs[dd]))

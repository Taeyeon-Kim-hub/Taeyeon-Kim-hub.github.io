################################################################################
#  Retrospective analysis : Total (single-unit) model
################################################################################
setwd("D:\\Project\\Thysis\\RSMS\\RSMS_Code")
library(TMB)

source("Retrospective_Total_cpp.R")
source("Retrospective_functions.R")
dll_total_retro <- "age_structured_model_total_retro"

MAX_PEEL   <- 4
START_YEAR <- 2000

# ==============================================================================
# 1. Base setting (same as Age_structure_Total_RUN.R)
# ==============================================================================
nages            <- 6
nyrs             <- nrow(data_yield_mackerel)
mat_at_age       <- c(0.6, 0.85, 1.0, 1.0, 1.0, 1.0)
CAA_obs_matrix   <- as.matrix(data_age_comp_annual[, -1])
SS_age_vec       <- rowSums(CAA_obs_matrix)
ratio_female_val <- 0.6
M_val            <- 0.53
Fref_vec         <- seq(0, 2.0, length.out = 100)
lambda_vec       <- c(1.0, 1.0, 1.0, 1.0, 1.0, 1.0)
bounds_q         <- c(exp(-40.0), exp(-2.0))

total_setting <- list(
  WAA           = mean_WAA_Total,
  Spawn_month   = 4,
  musig_logit_h = c(0.6, 1.5),
  CV_yield      = 0.05,
  CV_cpue       = 0.15,
  init = list(
    log_Rec_fir = 20, logR0 = 21, logRec = rep(20, nyrs),
    log_a50 = log(2.0), log_a95 = log(3.0),
    logit_q = -5.0,
    logit_h = 0.59,
    logF1 = log(0.2), logFt = rep(log(0.2), nyrs),
    log_sig_logF = log(0.2), log_sig_logRec = log(0.4), logtheta = log(0.05)
  ),
  low = list(
    "log_Rec_fir" = log(10000), "logR0" = log(10000),
    "log_a50" = log(0.00001), "log_a95" = log(1.0),
    "logit_q" = -30.0,
    "logit_h" = -5.0,
    "logF1" = log(0.001), "log_sig_logF" = log(0.01),
    "log_sig_logRec" = log(0.001), "logtheta" = log(0.0000001)
  ),
  up = list(
    "log_Rec_fir" = log(1e20), "logR0" = log(1e20),
    "log_a50" = log(10.0), "log_a95" = log(15.0),
    "logit_q" = 30.0,
    "logit_h" = 10.0,
    "logF1" = log(5.0), "log_sig_logF" = log(2.0),
    "log_sig_logRec" = log(2.0), "logtheta" = log(100.0)
  )
)

# ==============================================================================
# 2. Retrospective runs
# ==============================================================================
# Settings changed for specific peels only (other peels use total_setting)
#   Peels 1 to 3 (terminal years 2023 to 2021): tighter CVs
#   (peel 0 keeps CV_yield 0.05, CV_cpue 0.15)
peel_override_T <- list(
  "1" = list(CV_yield = 0.03, CV_cpue = 0.10),
  "2" = list(CV_yield = 0.03, CV_cpue = 0.10),
  "3" = list(CV_yield = 0.03, CV_cpue = 0.10)
)

retro_T <- run_retrospective("Total", total_setting, dll_total_retro,
                             override = peel_override_T)

# ==============================================================================
# 3. Convergence check
# ==============================================================================
check_T <- check_retro(retro_T)
check_T
fail_detail(retro_T, check_T)

# Peel 0 should reproduce the full Total model
result_T <- readRDS("result_Total.rds")
cbind(retro_peel0 = retro_T$peels$peel0$sel$mu_mat,
      full_model  = result_T$sdrep$par.fixed[c("log_a50", "log_a95")])

# ==============================================================================
# 4. Mohn's rho
# ==============================================================================
rho_T <- mohns_rho(retro_T)

# ==============================================================================
# 5. Save (only when every peel passed the check)
# ==============================================================================
if (all(check_T$pass)) {
  saveRDS(list(retro = retro_T, rho = rho_T, check = check_T), file = "retro_Total.rds")
  cat(">>> retro_Total.rds saved\n")
} else {
  cat(">>> Not saved: check the peels with pass = FALSE\n")
}

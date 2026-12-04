################################################################################
#  Retrospective analysis : area models (Southeast, West, South)
################################################################################
setwd("D:\\Project\\RSMS\\RSMS_Code")
library(TMB)

source("Retrospective_Area_cpp.R")
source("Retrospective_functions.R")
dll_area_retro <- "age_structured_model_area_retro"

# ------------------------------------------------------------------------------
# 0. Input data
#    data_yield_mackerel, data_cpue_mackerel : columns "East", "West", "South"
#    data_age_comp_annual                    : col 1 = Year, others = age 1 to 6+
#    mean_WAA_East, mean_WAA_West, mean_WAA_South
# ------------------------------------------------------------------------------
# source("Data_preparation.R")

MAX_PEEL   <- 4
START_YEAR <- 2000

# Selectivity prior for each peel
#   "peel" : Total model fitted to the same peeled data (default)
#   "full" : Total model fitted to all years (selectivity_prior_total.rds)
PRIOR_MODE <- "peel"

# ==============================================================================
# 1. Base setting (same as Age_structure_Area_RUN.R)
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

area_label <- c(East = "Southeast", West = "West", South = "South")

low_common <- list(
  "log_Rec_fir" = log(10000), "logR0" = log(10000),
  "log_a50" = log(0.00001), "log_a95" = log(1.0),
  "logit_q" = -30.0,
  "logit_h" = -5.0,
  "logF1" = log(0.001), "log_sig_logF" = log(0.01),
  "log_sig_logRec" = log(0.001), "logtheta" = log(0.0000001)
)
up_common <- list(
  "log_Rec_fir" = log(1e20), "logR0" = log(1e20),
  "log_a50" = log(10.0), "log_a95" = log(15.0),
  "logit_q" = 30.0,
  "logit_h" = 10.0,
  "logF1" = log(5.0), "log_sig_logF" = log(2.0),
  "log_sig_logRec" = log(2.0), "logtheta" = log(100.0)
)

make_init <- function(log_Rec_fir, logR0, logRec0) {
  list(
    log_Rec_fir = log_Rec_fir, logR0 = logR0, logRec = rep(logRec0, nyrs),
    log_a50 = log(2.0), log_a95 = log(3.0),
    logit_q = -5.0,
    logit_h = 0.59,
    logF1 = log(0.2), logFt = rep(log(0.2), nyrs),
    log_sig_logF = log(0.2), log_sig_logRec = log(0.4), logtheta = log(0.05)
  )
}

area_settings <- list(
  East = list(
    WAA = mean_WAA_East,
    Spawn_month = 3, musig_logit_h = c(0.6, 1.5),
    CV_yield = 0.05, CV_cpue = 0.10,
    init = make_init(log_Rec_fir = 18, logR0 = 20, logRec0 = 18),
    low = low_common, up = up_common
  ),
  
  West = list(
    WAA = mean_WAA_West,
    Spawn_month = 4, musig_logit_h = c(0.64, 0.8),
    CV_yield = 0.01, CV_cpue = 0.05,
    init = make_init(log_Rec_fir = 19, logR0 = 22, logRec0 = 18),
    low = low_common, up = up_common
  ),
  
  South = list(
    WAA = mean_WAA_South,
    Spawn_month = 4, musig_logit_h = c(0.6, 1.5),
    CV_yield = 0.05, CV_cpue = 0.15,
    init = make_init(log_Rec_fir = 19, logR0 = 20, logRec0 = 18),
    low = low_common,
    up = modifyList(up_common, list("logF1" = log(8.0)))
  )
)

# ==============================================================================
# 2. Selectivity prior for each peel
# ==============================================================================
prior_full <- readRDS("selectivity_prior_total.rds")
retro_T    <- readRDS("retro_Total.rds")$retro

prior_for <- function(p) {
  if (PRIOR_MODE == "full") return(prior_full)
  pk <- retro_T$peels[[p + 1]]
  if (!pk$ok) {
    message("  ! Total peel ", p, " not converged; full-period prior used")
    return(prior_full)
  }
  pk$sel
}

# ==============================================================================
# 3. Retrospective runs
# ==============================================================================
# Settings changed for specific peels only (other peels use area_settings)
#   Southeast peel 1 (2023): CV_yield 0.03, CV_cpue 0.07   (trial)
#   Southeast peel 2 (2022): CV_yield 0.01, CV_cpue 0.05
#   Southeast peel 3 (2021): CV_cpue 0.15
#   West peel 1 (2023)     : CV_yield 0.03, CV_cpue 0.07
#   West peel 3 (2021)     : CV_yield 0.10, CV_cpue 0.15
#   West peels 2 and 4     : CVs increase linearly with the number of peeled years
#                            (peel 0 keeps CV_yield 0.01, CV_cpue 0.05)
#   South peels 1 to 3     : CV_yield 0.02, CV_cpue 0.07 (peel 0: 0.05, 0.15)

# West CV schedule: CV(p) = CV(peel 0) + step * p   (CV_yield < CV_cpue at every peel)
cv_step_W <- c(CV_yield = 0.025, CV_cpue = 0.025)
cv_schedule <- function(set, step, peels = 1:MAX_PEEL) {
  out <- lapply(peels, function(p)
    list(CV_yield = set$CV_yield + step[["CV_yield"]] * p,
         CV_cpue  = set$CV_cpue  + step[["CV_cpue"]]  * p))
  setNames(out, as.character(peels))
}

peel_override <- list(
  East  = list("1" = list(CV_yield = 0.03, CV_cpue = 0.07),    # trial: peel 1 (2023)
               "2" = list(CV_yield = 0.01, CV_cpue = 0.05),
               "3" = list(CV_cpue = 0.15)),
  West  = cv_schedule(area_settings$West, cv_step_W),
  South = list("1" = list(CV_yield = 0.02, CV_cpue = 0.07),    # peels 1 to 3: tighter
               "2" = list(CV_yield = 0.02, CV_cpue = 0.07),    # (peel 0: 0.05, 0.15)
               "3" = list(CV_yield = 0.02, CV_cpue = 0.07))
)

# West peels 1 and 3: looser CVs than the schedule
peel_override$West[["1"]] <- list(CV_yield = 0.03, CV_cpue = 0.07)    # 2023
peel_override$West[["3"]] <- list(CV_yield = 0.10, CV_cpue = 0.15)    # 2021

# CVs used in every peel (check before running)
do.call(rbind, lapply(names(area_settings), function(a) {
  do.call(rbind, lapply(0:MAX_PEEL, function(p) {
    s <- modifyList(area_settings[[a]], if (is.null(peel_override[[a]][[as.character(p)]])) list()
                    else peel_override[[a]][[as.character(p)]])
    data.frame(area = area_label[a], peel = p, CV_yield = s$CV_yield, CV_cpue = s$CV_cpue)
  }))
}))

RETRO_AREA <- list()
for (a in names(area_settings)) {
  RETRO_AREA[[a]] <- list(retro = run_retrospective(a, area_settings[[a]], dll_area_retro,
                                                    prior_for = prior_for,
                                                    override  = peel_override[[a]]))
}

# ==============================================================================
# 4. Convergence check (all areas and peels)
# ==============================================================================
for (a in names(RETRO_AREA)) RETRO_AREA[[a]]$check <- check_retro(RETRO_AREA[[a]]$retro)

check_area <- do.call(rbind, lapply(RETRO_AREA, function(x) x$check))
check_area$region <- area_label[check_area$region]
rownames(check_area) <- NULL
check_area

for (a in names(RETRO_AREA)) fail_detail(RETRO_AREA[[a]]$retro, RETRO_AREA[[a]]$check)

# ==============================================================================
# 5. Mohn's rho
# ==============================================================================
for (a in names(RETRO_AREA)) RETRO_AREA[[a]]$rho <- mohns_rho(RETRO_AREA[[a]]$retro)

rho_tbl <- rbind(readRDS("retro_Total.rds")$rho$rho,
                 t(sapply(RETRO_AREA, function(x) x$rho$rho)))
rownames(rho_tbl) <- c("Total", area_label[names(RETRO_AREA)])
round(rho_tbl, 3)

# ==============================================================================
# 6. Save (only when every peel passed; used by Figure 10)
# ==============================================================================
if (all(check_area$pass)) {
  saveRDS(RETRO_AREA, file = "retro_Area.rds")
  cat(">>> retro_Area.rds saved\n")
} else {
  cat(">>> Not saved: check the peels with pass = FALSE\n")
}


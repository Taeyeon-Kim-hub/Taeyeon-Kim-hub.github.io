################################################################################
#  Area models (Southeast, West, South) : RUN script
################################################################################
setwd("D:\\Project\\Thysis\\RSMS\\RSMS_Code")
library(TMB)
source("Model_area_final_cpp.R")

dll_area <- "age_structured_model_area"

sel_prior <- readRDS("selectivity_prior_total.rds")   # mu_mat, V_mat (log scale)
result_T  <- readRDS("result_Total.rds")

# ==============================================================================
# 1. Base setting (common)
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

# ==============================================================================
# 2. Area-specific setting
# ==============================================================================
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
# 3. Run TMB (area)
# ==============================================================================
run_tmb_area <- function(area, set, prior, dll_name = dll_area) {
  
  data <- list(
    nyears = nyrs, nages = nages,
    WAA_ini = matrix(rep(set$WAA, nyrs), nrow = nyrs, ncol = nages, byrow = TRUE),
    CAA_obs = CAA_obs_matrix,
    yield = as.numeric(data_yield_mackerel[, area]),
    CPUE  = as.numeric(data_cpue_mackerel[, area]),
    lambda = lambda_vec, Spawn_month = set$Spawn_month, range_q = bounds_q,
    M = M_val, maturate = mat_at_age, Fref = Fref_vec, SS_age = SS_age_vec,
    musig_logit_h = set$musig_logit_h,
    ratio_female = ratio_female_val,
    CV_yield = set$CV_yield,
    CV_cpue  = set$CV_cpue,
    mu_mat = as.numeric(prior$mu_mat),          # selectivity prior (Total model)
    V_mat  = as.matrix(prior$V_mat)
  )
  
  obj <- MakeADFun(data = data, parameters = set$init, DLL = dll_name,
                   random = c("logRec", "logFt"), map = list(), silent = TRUE)
  
  lower_vec <- setNames(rep(-Inf, length(obj$par)), names(obj$par))
  upper_vec <- setNames(rep( Inf, length(obj$par)), names(obj$par))
  for (p in names(set$low)) lower_vec[names(lower_vec) == p] <- set$low[[p]]
  for (p in names(set$up))  upper_vec[names(upper_vec) == p] <- set$up[[p]]
  
  fit <- nlminb(start = obj$par, objective = obj$fn, gradient = obj$gr,
                lower = lower_vec, upper = upper_vec,
                control = list(eval.max = 10000, iter.max = 10000))
  
  sdrep   <- sdreport(obj)
  reports <- obj$report()
  
  list(region = area, fit = fit, obj = obj, sdrep = sdrep, reports = reports,
       summ = summary(sdrep),
       F_msy = Fref_vec[which.max(reports$Yield_F)],
       F40   = Fref_vec[which.min(abs(reports$SPR - 0.4))])
}

result_E <- run_tmb_area("East",  area_settings$East,  sel_prior)
result_W <- run_tmb_area("West",  area_settings$West,  sel_prior)
result_S <- run_tmb_area("South", area_settings$South, sel_prior)

results_area <- list(East = result_E, West = result_W, South = result_S)

# ==============================================================================
# 4. Convergence check
# ==============================================================================
check_tbl <- do.call(rbind, lapply(results_area, function(r) {
  data.frame(area        = area_label[r$region],
             convergence = r$fit$convergence,                 # 0 = converged
             pdHess      = r$sdrep$pdHess,                    # TRUE = positive-definite
             max_grad    = max(abs(r$sdrep$gradient.fixed)),
             nll_prior   = r$reports$nll[7])                  # selectivity prior term
}))
check_tbl

# Parameters with missing standard errors
for (r in results_area) {
  df <- as.data.frame(r$summ)
  cat("\n--", area_label[r$region], "--\n")
  print(df[is.na(df$`Std. Error`) | is.nan(df$`Std. Error`), ])
}

# ------------------------------------------------------------------------------
# 4-1. Bound check (estimates sitting on lower / upper bounds)
# ------------------------------------------------------------------------------
bound_check <- function(r, set, tol = 1e-3) {
  est <- r$fit$par
  nm  <- names(est)
  lo  <- sapply(nm, function(p) if (!is.null(set$low[[p]])) set$low[[p]] else -Inf)
  up  <- sapply(nm, function(p) if (!is.null(set$up[[p]]))  set$up[[p]]  else  Inf)
  data.frame(parameter = nm,
             estimate  = round(est, 4),
             lower     = round(lo, 4),
             upper     = round(up, 4),
             hit       = ifelse(abs(est - lo) < tol, "LOWER",
                                ifelse(abs(est - up) < tol, "UPPER", "")),
             row.names = NULL)
}

bound_list <- list(
  Total     = bound_check(result_T, list(low = low_common, up = up_common)),
  Southeast = bound_check(result_E, area_settings$East),
  West      = bound_check(result_W, area_settings$West),
  South     = bound_check(result_S, area_settings$South)
)

bound_list

lapply(bound_list, function(x) x[x$hit != "", ])
# ==============================================================================
# 5. Estimates by area
# ==============================================================================
summary(result_E$sdrep, select = "fixed")
summary(result_W$sdrep, select = "fixed")
summary(result_S$sdrep, select = "fixed")

key_par <- c("Rec_fir", "R0", "h", "q", "a50", "a95", "F1", "sig_logF", "sig_logRec", "theta")
est_tbl <- sapply(list(Total = result_T$sdrep, Southeast = result_E$sdrep,
                       West = result_W$sdrep, South = result_S$sdrep),
                  function(sd) summary(sd, select = "report")[key_par, "Estimate"])
round(est_tbl, 4)

# ==============================================================================
# 6. Reference points
# ==============================================================================
ref_tbl <- rbind(
  data.frame(area  = "Total",
             MSY   = result_T$reports$MSY,
             F_MSY = Fref_vec[which.max(result_T$reports$Yield_F)],
             F40   = Fref_vec[which.min(abs(result_T$reports$SPR - 0.4))]),
  do.call(rbind, lapply(results_area, function(r) {
    data.frame(area = area_label[r$region], MSY = r$reports$MSY,
               F_MSY = r$F_msy, F40 = r$F40)
  }))
)
rownames(ref_tbl) <- NULL
ref_tbl

# ==============================================================================
# 5-1. Selectivity estimates (Total vs areas)
# ==============================================================================
sel_models <- list(Total = result_T, Southeast = result_E, West = result_W, South = result_S)

# a50, a95 (natural scale; Estimate and SE)
sel_par_tbl <- do.call(rbind, lapply(names(sel_models), function(k) {
  s <- summary(sel_models[[k]]$sdrep, select = "report")[c("a50", "a95"), ]
  data.frame(model = k,
             a50 = s["a50", "Estimate"], a50_SE = s["a50", "Std. Error"],
             a95 = s["a95", "Estimate"], a95_SE = s["a95", "Std. Error"])
}))
sel_par_tbl

# Selectivity at age (ages 1 to 6+)
sel_age_tbl <- sapply(sel_models, function(r) r$reports$Sel)
rownames(sel_age_tbl) <- c(paste0("Age", 1:(nages - 1)), paste0("Age", nages, "+"))
round(sel_age_tbl, 4)

# ==============================================================================
# 7. Save results (used by Age_structure_Diagnostics.R)
# ==============================================================================
saveRDS(results_area, file = "result_Area.rds")


################################################################################
#  Total (single-unit) model : RUN script
################################################################################
setwd("D:\\Project\\Thysis\\RSMS\\RSMS_Code")
library(TMB)
source("Model_total_final_cpp.R")
dll_total <- "age_structured_model_total"

# ==============================================================================
# 1. Base setting (common)
# ==============================================================================
nages            <- 6
nyrs             <- nrow(data_yield_mackerel)
years            <- 2000:(2000 + nyrs - 1)
ages             <- 1:nages
mat_at_age       <- c(0.6, 0.85, 1.0, 1.0, 1.0, 1.0)
CAA_obs_matrix   <- as.matrix(data_age_comp_annual[, -1])
SS_age_vec       <- rowSums(CAA_obs_matrix)
ratio_female_val <- 0.6
M_val            <- 0.53
Fref_vec         <- seq(0, 2.0, length.out = 100)
lambda_vec       <- c(1.0, 1.0, 1.0, 1.0, 1.0, 1.0)
bounds_q         <- c(exp(-40.0), exp(-2.0))

# ==============================================================================
# 2. Total-specific setting
# ==============================================================================
total_setting <- list(
  Spawn_month   = 4,
  musig_logit_h = c(0.6, 1.5),   # non-informative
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
# 3. Run TMB (Total)
# ==============================================================================
run_tmb_total <- function(set, dll_name = dll_total) {

  data <- list(
    nyears = nyrs, nages = nages,
    WAA_ini = matrix(rep(mean_WAA_Total, nyrs), nrow = nyrs, ncol = nages, byrow = TRUE),
    CAA_obs = CAA_obs_matrix,
    yield = as.numeric(data_yield_mackerel[, "Total"]),
    CPUE  = as.numeric(data_cpue_mackerel[, "Total"]),
    lambda = lambda_vec, Spawn_month = set$Spawn_month, range_q = bounds_q,
    M = M_val, maturate = mat_at_age, Fref = Fref_vec, SS_age = SS_age_vec,
    musig_logit_h = set$musig_logit_h,
    ratio_female = ratio_female_val,
    CV_yield = set$CV_yield,
    CV_cpue  = set$CV_cpue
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

  sdrep <- sdreport(obj)
  list(region = "Total", fit = fit, obj = obj, sdrep = sdrep, reports = obj$report())
}

result_T <- run_tmb_total(total_setting)

# ==============================================================================
# 4. Convergence check
# ==============================================================================
fit_T       <- result_T$fit
sdrep_T     <- result_T$sdrep
reports_T   <- result_T$reports
summestim_T <- summary(sdrep_T)

fit_T$convergence                                   # 0 = converged
sdrep_T$pdHess                                      # TRUE = positive-definite Hessian
max(abs(sdrep_T$gradient.fixed))                    # max |gradient|

# Error checking
summ_df <- as.data.frame(summestim_T)
summ_df[is.na(summ_df$`Std. Error`) | is.nan(summ_df$`Std. Error`), ]  

# ==============================================================================
# 5. Selectivity prior for the area models  (log scale)
# ==============================================================================
idx_sel <- c("log_a50", "log_a95")
mu_mat  <- sdrep_T$par.fixed[idx_sel]
V_mat   <- sdrep_T$cov.fixed[idx_sel, idx_sel]

mu_mat
V_mat
exp(mu_mat)                                         # a50, a95 (natural scale)
cov2cor(V_mat)                                      # correlation between log_a50 and log_a95

saveRDS(list(mu_mat = mu_mat, V_mat = V_mat), file = "selectivity_prior_total.rds")

# ==============================================================================
# 6. Reference points
# ==============================================================================
YPR_vec_T      <- reports_T$YPR
SPR_ratio_T    <- reports_T$SPR
Yield_eq_vec_T <- reports_T$Yield_F
MSY_T          <- reports_T$MSY

F_msy_T <- Fref_vec[which.max(Yield_eq_vec_T)]
F40_T   <- Fref_vec[which.min(abs(SPR_ratio_T - 0.4))]

c(MSY = MSY_T, F_MSY = F_msy_T, F40 = F40_T)

saveRDS(result_T, file = "result_Total.rds")

# ==============================================================================
# [Plot 1] Yield & CPUE goodness of fit (Total)
# ==============================================================================
par(mfrow = c(1, 2), mar = c(5, 5, 2, 3), oma = c(0, 0, 2, 0))

# 1-1. Yield
obs_yield_T  <- reports_T$yield
pred_yield_T <- reports_T$Yield_hat / 1000
sig_yield_T  <- reports_T$sig_yield
yield_low_T  <- exp(log(pred_yield_T) - 1.96 * sig_yield_T)
yield_up_T   <- exp(log(pred_yield_T) + 1.96 * sig_yield_T)

plot(years, obs_yield_T,
     ylim = c(0, max(c(obs_yield_T, yield_up_T, MSY_T), na.rm = TRUE) * 1.2),
     xlab = "Year", ylab = "MT", main = "Yield - Total",
     cex.lab = 1.5, cex.axis = 1.5, cex.main = 2.0, type = "n")
polygon(c(years, rev(years)), c(yield_low_T, rev(yield_up_T)),
        col = adjustcolor("gray50", alpha.f = 0.35), border = NA)
lines(years, pred_yield_T, col = "red", lwd = 3)
points(years, obs_yield_T, pch = 1, cex = 1.2, lwd = 1.5)
abline(h = MSY_T, col = "blue", lty = 2, lwd = 2)

# 1-2. CPUE
obs_cpue_T  <- reports_T$CPUE
pred_cpue_T <- reports_T$predcpue
sig_cpue_T  <- reports_T$sig_cpue
cpue_low_T  <- exp(log(pred_cpue_T) - 1.96 * sig_cpue_T)
cpue_up_T   <- exp(log(pred_cpue_T) + 1.96 * sig_cpue_T)

plot(years, obs_cpue_T,
     ylim = c(0, max(c(obs_cpue_T, cpue_up_T), na.rm = TRUE) * 1.2),
     xlab = "Year", ylab = "MT/Fishing effort", main = "CPUE - Total",
     cex.lab = 1.5, cex.axis = 1.5, cex.main = 2.0, type = "n")
polygon(c(years, rev(years)), c(cpue_low_T, rev(cpue_up_T)),
        col = adjustcolor("gray50", alpha.f = 0.35), border = NA)
lines(years, pred_cpue_T, col = "red", lwd = 3)
points(years, obs_cpue_T, pch = 1, cex = 1.2, lwd = 1.5)

# ==============================================================================
# [Plot 2] Age composition fit (Total)
# ==============================================================================
grid_dim <- ceiling(sqrt(nyrs))
par(mfrow = c(grid_dim, grid_dim), oma = c(2, 2, 3, 1), mar = c(2, 2, 1.5, 1), cex = 1.0)

CAA_obs_T  <- reports_T$CAA_obs
CAA_pred_T <- reports_T$CAA_pred

for (i in 1:nyrs) {
  obs_freq  <- (CAA_obs_T[i, ]  / sum(CAA_obs_T[i, ]))  * SS_age_vec[i]
  pred_freq <- (CAA_pred_T[i, ] / sum(CAA_pred_T[i, ])) * SS_age_vec[i]
  y_max <- max(c(obs_freq, pred_freq), na.rm = TRUE) * 1.1
  if (is.na(y_max) | y_max == 0) y_max <- 1
  plot(ages, obs_freq, type = "h", ylim = c(0, y_max), main = paste(years[i]),
       xlab = "", ylab = "", lwd = 5, col = "black")
  lines(ages, pred_freq, col = "red", lwd = 3)
}
mtext("Age Composition - Total", side = 3, outer = TRUE, cex = 1.5, font = 2)
mtext("Age",       side = 1, outer = TRUE, line = 0.5, cex = 1.2)
mtext("Frequency", side = 2, outer = TRUE, line = 0.5, cex = 1.2)

# ==============================================================================
# [Plot 3] SPR & equilibrium yield curves (Total)
# ==============================================================================
par(mfrow = c(1, 2), mar = c(5, 5, 3, 2), oma = c(0, 0, 0, 0))

# 3-1. SPR
plot(Fref_vec, SPR_ratio_T, type = "l", col = "black", lwd = 3,
     xlab = "Fishing mortality (F)", ylab = "SPR Ratio", ylim = c(0, 1.0),
     main = "SPR - Total", cex.lab = 1.5, cex.axis = 1.5, cex.main = 1.8)
abline(h = c(0.3, 0.4), col = c("red", "orange"), lty = 2, lwd = 2)
abline(v = F40_T, col = "orange", lty = 3, lwd = 2)
text(x = max(Fref_vec) * 0.85, y = 0.45, "40% SPR", col = "orange", font = 2, cex = 1.2)
text(x = max(Fref_vec) * 0.85, y = 0.35, "30% SPR", col = "red",    font = 2, cex = 1.2)

# 3-2. Equilibrium yield
plot(Fref_vec, Yield_eq_vec_T / 10000, type = "l", col = "black", lwd = 4,
     xlab = "Fishing Mortality (F)",
     ylab = expression(paste("Yield (x ", 10^4, " MT)")),
     main = "Yield Curve - Total",
     cex.lab = 1.5, cex.axis = 1.2, cex.main = 1.8,
     ylim = c(0, max(Yield_eq_vec_T / 10000, na.rm = TRUE) * 1.2))
points(F_msy_T, MSY_T / 10000, pch = 19, col = "red", cex = 2.5)
abline(v = F_msy_T,       col = "red",  lty = 2, lwd = 2)
abline(h = MSY_T / 10000, col = "blue", lty = 2, lwd = 2)
text(x = F_msy_T + 0.05, y = (MSY_T / 10000) * 0.4,
     paste0("F_msy = ", round(F_msy_T, 2)), col = "red", font = 2, cex = 1.3, pos = 4)
text(x = max(Fref_vec) * 0.4, y = (MSY_T / 10000) * 1.05,
     paste0("MSY = ", round(MSY_T / 10000, 2), " (x10^4 MT)"), col = "red", font = 2, cex = 1.3)

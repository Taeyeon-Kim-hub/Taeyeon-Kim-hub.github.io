################################################################################
#  GOF.R : goodness of fit and comparison of the single-unit and area models
################################################################################
library(TMB)

result_T     <- readRDS("result_Total.rds")
results_area <- readRDS("result_Area.rds")

# ==============================================================================
# 0. Common setting
# ==============================================================================
Fref_vec   <- seq(0, 2.0, length.out = 100)          # same as the RUN scripts
nyrs       <- length(result_T$reports$yield)
years      <- 2000:(2000 + nyrs - 1)
ages       <- 1:ncol(result_T$reports$CAA_obs)
SS_age_vec <- rowSums(result_T$reports$CAA_obs)

area_label <- c(East = "Southeast", West = "West", South = "South")
area_col   <- c(Total = "black", East = "#4477AA", West = "#EE6677", South = "#228833")   # same colours as the paper

get_est <- function(summ, name) summ[rownames(summ) == name, "Estimate"]
summ_T  <- summary(result_T$sdrep)

# Reference points for each model
# F_MSY: grid maximum; F40%: linear interpolation (same as the paper)
ref_point <- function(rp) {
  c(F_msy = Fref_vec[which.max(rp$Yield_F)],
    F40   = approx(rp$SPR, Fref_vec, xout = 0.4)$y)
}
models <- c(list(Total = result_T), results_area)
labels <- c(Total = "Single unit", area_label)

# ==============================================================================
# 1. Goodness of fit by model (Total, Southeast, West, South)
# ==============================================================================
plot_fit <- function(rp, lab) {
  rf <- ref_point(rp)

  # ---- [Plot 1] Yield & CPUE ----
  par(mfrow = c(1, 2), mar = c(5, 5, 2, 3), oma = c(0, 0, 2, 0))

  obs_y  <- rp$yield
  pred_y <- rp$Yield_hat / 1000
  low_y  <- exp(log(pred_y) - 1.96 * rp$sig_yield)
  up_y   <- exp(log(pred_y) + 1.96 * rp$sig_yield)
  plot(years, obs_y, type = "n",
       ylim = c(0, max(c(obs_y, up_y, rp$MSY), na.rm = TRUE) * 1.2),
       xlab = "Year", ylab = "MT", main = paste("Yield -", lab),
       cex.lab = 1.5, cex.axis = 1.5, cex.main = 2.0)
  polygon(c(years, rev(years)), c(low_y, rev(up_y)),
          col = adjustcolor("gray50", alpha.f = 0.35), border = NA)
  lines(years, pred_y, col = "red", lwd = 3)
  points(years, obs_y, pch = 1, cex = 1.2, lwd = 1.5)
  abline(h = rp$MSY, col = "blue", lty = 2, lwd = 2)

  obs_c  <- rp$CPUE
  pred_c <- rp$predcpue
  low_c  <- exp(log(pred_c) - 1.96 * rp$sig_cpue)
  up_c   <- exp(log(pred_c) + 1.96 * rp$sig_cpue)
  plot(years, obs_c, type = "n",
       ylim = c(0, max(c(obs_c, up_c), na.rm = TRUE) * 1.2),
       xlab = "Year", ylab = "CPUE (MT / (vessel tonnage x fishing days))", main = paste("CPUE -", lab),
       cex.lab = 1.5, cex.axis = 1.5, cex.main = 2.0)
  polygon(c(years, rev(years)), c(low_c, rev(up_c)),
          col = adjustcolor("gray50", alpha.f = 0.35), border = NA)
  lines(years, pred_c, col = "red", lwd = 3)
  points(years, obs_c, pch = 1, cex = 1.2, lwd = 1.5)

  # ---- [Plot 2] Age composition ----
  grid_dim <- ceiling(sqrt(nyrs))
  par(mfrow = c(grid_dim, grid_dim), oma = c(2, 2, 3, 1), mar = c(2, 2, 1.5, 1), cex = 1.0)
  for (i in 1:nyrs) {
    obs_f  <- (rp$CAA_obs[i, ]  / sum(rp$CAA_obs[i, ]))  * SS_age_vec[i]
    pred_f <- (rp$CAA_pred[i, ] / sum(rp$CAA_pred[i, ])) * SS_age_vec[i]
    y_max <- max(c(obs_f, pred_f), na.rm = TRUE) * 1.1
    if (is.na(y_max) | y_max == 0) y_max <- 1
    plot(ages, obs_f, type = "h", ylim = c(0, y_max), main = paste(years[i]),
         xlab = "", ylab = "", lwd = 5, col = "black")
    lines(ages, pred_f, col = "red", lwd = 3)
  }
  mtext(paste("Age Composition -", lab), side = 3, outer = TRUE, cex = 1.5, font = 2)
  mtext("Age",       side = 1, outer = TRUE, line = 0.5, cex = 1.2)
  mtext("Frequency", side = 2, outer = TRUE, line = 0.5, cex = 1.2)

  # ---- [Plot 3] SPR & equilibrium yield ----
  par(mfrow = c(1, 2), mar = c(5, 5, 3, 2), oma = c(0, 0, 0, 0))
  plot(Fref_vec, rp$SPR, type = "l", col = "black", lwd = 3,
       xlab = "Fishing mortality (F)", ylab = "SPR Ratio", ylim = c(0, 1.0),
       main = paste("SPR -", lab), cex.lab = 1.5, cex.axis = 1.5, cex.main = 1.8)
  abline(h = c(0.3, 0.4), col = c("red", "orange"), lty = 2, lwd = 2)
  abline(v = rf["F40"], col = "orange", lty = 3, lwd = 2)
  text(x = max(Fref_vec) * 0.85, y = 0.45, "40% SPR", col = "orange", font = 2, cex = 1.2)
  text(x = max(Fref_vec) * 0.85, y = 0.35, "30% SPR", col = "red",    font = 2, cex = 1.2)

  plot(Fref_vec, rp$Yield_F / 10000, type = "l", col = "black", lwd = 4,
       xlab = "Fishing Mortality (F)",
       ylab = expression(paste("Yield (x ", 10^4, " MT)")),
       main = paste("Yield Curve -", lab),
       cex.lab = 1.5, cex.axis = 1.2, cex.main = 1.8,
       ylim = c(0, max(rp$Yield_F / 10000, na.rm = TRUE) * 1.2))
  points(rf["F_msy"], rp$MSY / 10000, pch = 19, col = "red", cex = 2.5)
  abline(v = rf["F_msy"],    col = "red",  lty = 2, lwd = 2)
  abline(h = rp$MSY / 10000, col = "blue", lty = 2, lwd = 2)
  text(x = rf["F_msy"] + 0.05, y = (rp$MSY / 10000) * 0.4,
       paste0("F_msy = ", round(rf["F_msy"], 2)), col = "red", font = 2, cex = 1.3, pos = 4)
  text(x = max(Fref_vec) * 0.4, y = (rp$MSY / 10000) * 1.05,
       paste0("MSY = ", round(rp$MSY / 10000, 2), " (x10^4 MT)"), col = "red", font = 2, cex = 1.3)
}

for (k in names(models)) plot_fit(models[[k]]$reports, labels[k])

# ==============================================================================
# 2. Single unit vs sum of areas (Biomass, SSB, Recruitment)
# ==============================================================================
compare_sum <- function(total_vec, area_list, ylab, main) {
  area_sum <- Reduce(`+`, area_list)
  par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))
  plot(years, total_vec, type = "l", col = "black", lwd = 4,
       xlab = "Year", ylab = ylab, main = main,
       ylim = c(0, max(c(total_vec, area_sum), na.rm = TRUE) * 1.2),
       cex.lab = 1.5, cex.axis = 1.5, cex.main = 1.8)
  lines(years, area_sum, col = "black", lwd = 4, lty = 2)
  legend("bottomright", legend = c("Single unit", "Sum of three areas"),
         col = "black", lwd = 4, lty = c(1, 2), cex = 1.3, bty = "n")
}

# Biomass (x 10^4 MT)
compare_sum(result_T$reports$Biomass_temp / 1000 / 1e4,
            lapply(results_area, function(r) r$reports$Biomass_temp / 1000 / 1e4),
            expression(paste("Biomass (x ", 10^4, " MT)")), "Biomass Trend Comparison")

# SSB (x 10^4 MT)
compare_sum(get_est(summ_T, "SSB") / 1e4,
            lapply(results_area, function(r) get_est(r$summ, "SSB") / 1e4),
            expression(paste("SSB (x ", 10^4, " MT)")), "SSB Trend Comparison")

# Recruitment (x 10^6 fish)
compare_sum(get_est(summ_T, "Rec") / 1e6,
            lapply(results_area, function(r) get_est(r$summ, "Rec") / 1e6),
            expression(paste("Recruitment (x ", 10^6, " fish)")), "Recruitment Trend Comparison")

# ==============================================================================
# 3. Equilibrium yield curves by area
# ==============================================================================
y_curves <- lapply(models, function(r) r$reports$Yield_F / 1e4)
f_msy    <- sapply(models, function(r) ref_point(r$reports)["F_msy"])
msy      <- sapply(models, function(r) r$reports$MSY / 1e4)
names(f_msy) <- names(msy) <- names(models)

par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))
plot(Fref_vec, y_curves$Total, type = "n",
     xlab = "Fishing Mortality (F)",
     ylab = expression(paste("Equilibrium Yield (x ", 10^4, " MT)")),
     main = "Equilibrium Yield Curves by Area",
     ylim = c(0, max(unlist(y_curves), na.rm = TRUE) * 1.1),
     cex.lab = 1.5, cex.axis = 1.5, cex.main = 1.8)
for (k in names(models)) {
  lines(Fref_vec, y_curves[[k]], col = area_col[k], lwd = ifelse(k == "Total", 4, 3))
  points(f_msy[k], msy[k], pch = 19, col = area_col[k], cex = 1)
  abline(v = f_msy[k], col = area_col[k], lty = 2, lwd = 1.5)
  text(f_msy[k] + 0.08, msy[k] + max(unlist(y_curves)) * 0.05,
       sprintf("F=%.2f", f_msy[k]), col = area_col[k], font = 2, cex = 1.2)
}
legend("topright", legend = c("Single unit", area_label),
       col = area_col[names(models)], lwd = c(4, 3, 3, 3), lty = 1, cex = 1.3, bty = "n")

# ==============================================================================
# 4. Fishing mortality by area
# ==============================================================================
Ft_list <- lapply(models, function(r) exp(get_est(summary(r$sdrep), "logFt")))

par(mfrow = c(1, 1), mar = c(5, 6, 4, 2))
plot(years, Ft_list$Total, type = "l", col = area_col["Total"], lwd = 4,
     xlab = "Year", ylab = "Fishing Mortality (F)",
     ylim = c(0, max(unlist(Ft_list), na.rm = TRUE) * 1.2),
     las = 1, cex.lab = 1.6, cex.axis = 1.5)
for (k in names(area_label)) lines(years, Ft_list[[k]], col = area_col[k], lwd = 3)
legend("topright", legend = c("Single unit", area_label),
       col = area_col[names(models)], lwd = c(4, 3, 3, 3), lty = 1, cex = 1.3, bty = "n")
box(lwd = 1.5)

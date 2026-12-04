################################################################################
#  Retrospective analysis : common functions
################################################################################

# ------------------------------------------------------------------------------
# 1. Data for one peel (the last 'peel' years removed)
#    prior = list(mu_mat, V_mat) for the area model; NULL for the Total model
# ------------------------------------------------------------------------------
make_peel_data <- function(region, set, peel, prior = NULL) {
  ny <- nyrs - peel
  data <- list(
    nyears = ny, nages = nages,
    WAA_ini = matrix(rep(set$WAA, ny), nrow = ny, ncol = nages, byrow = TRUE),
    CAA_obs = CAA_obs_matrix[1:ny, , drop = FALSE],
    yield = as.numeric(data_yield_mackerel[1:ny, region]),
    CPUE  = as.numeric(data_cpue_mackerel[1:ny, region]),
    lambda = lambda_vec, Spawn_month = set$Spawn_month, range_q = bounds_q,
    M = M_val, maturate = mat_at_age, Fref = Fref_vec, SS_age = SS_age_vec[1:ny],
    musig_logit_h = set$musig_logit_h,
    ratio_female = ratio_female_val,
    CV_yield = set$CV_yield,
    CV_cpue  = set$CV_cpue
  )
  if (!is.null(prior)) {
    data$mu_mat <- as.numeric(prior$mu_mat)
    data$V_mat  <- as.matrix(prior$V_mat)
  }
  data
}

# ------------------------------------------------------------------------------
# 2. Fit one peel
#    start = parameter list for a warm start (NULL = initial values in 'set')
# ------------------------------------------------------------------------------
fit_peel <- function(region, set, peel, dll, prior = NULL, start = NULL) {
  ny   <- nyrs - peel
  data <- make_peel_data(region, set, peel, prior)
  
  par0 <- if (is.null(start)) set$init else start
  par0$logRec <- par0$logRec[1:ny]
  par0$logFt  <- par0$logFt[1:ny]
  
  obj <- MakeADFun(data = data, parameters = par0, DLL = dll,
                   random = c("logRec", "logFt"), map = list(), silent = TRUE)
  
  lower_vec <- setNames(rep(-Inf, length(obj$par)), names(obj$par))
  upper_vec <- setNames(rep( Inf, length(obj$par)), names(obj$par))
  for (p in names(set$low)) lower_vec[names(lower_vec) == p] <- set$low[[p]]
  for (p in names(set$up))  upper_vec[names(upper_vec) == p] <- set$up[[p]]
  
  fit <- tryCatch(
    nlminb(start = obj$par, objective = obj$fn, gradient = obj$gr,
           lower = lower_vec, upper = upper_vec,
           control = list(eval.max = 10000, iter.max = 10000)),
    error = function(e) { message("  ! nlminb failed: ", conditionMessage(e)); NULL })
  
  sdrep <- if (is.null(fit)) NULL else
    tryCatch(sdreport(obj), error = function(e) { message("  ! sdreport failed"); NULL })
  
  out <- list(peel        = peel,
              ny          = ny,
              convergence = if (is.null(fit)) NA else fit$convergence,
              message     = if (is.null(fit)) "nlminb error" else fit$message,
              pdHess      = !is.null(sdrep) && isTRUE(sdrep$pdHess),
              max_grad    = if (is.null(sdrep)) NA_real_ else max(abs(sdrep$gradient.fixed)),
              bound_hit   = NA_character_,
              na_se       = NA_character_,
              series = NULL, sel = NULL, parList = NULL)
  out$ok <- !is.null(sdrep) && isTRUE(fit$convergence == 0) && out$pdHess
  
  # Estimates on a bound (tol 1e-3)
  if (!is.null(fit)) {
    est <- fit$par
    hit <- names(est)[abs(est - lower_vec) < 1e-3 | abs(est - upper_vec) < 1e-3]
    out$bound_hit <- paste(hit, collapse = ", ")
  }
  
  if (!is.null(sdrep)) {
    # Fixed effects with missing standard errors
    s_fix <- summary(sdrep, select = "fixed")
    se    <- s_fix[, "Std. Error"]
    out$na_se <- paste(rownames(s_fix)[is.na(se) | is.nan(se)], collapse = ", ")
    out$se_fixed <- setNames(se, rownames(s_fix))   # used for the large-SE check
    
    s <- summary(sdrep, select = "report")
    out$series <- list(Rec = s[rownames(s) == "Rec", "Estimate"],
                       SSB = s[rownames(s) == "SSB", "Estimate"],
                       Ft  = s[rownames(s) == "Ft",  "Estimate"])
    idx_sel <- c("log_a50", "log_a95")
    out$sel <- list(mu_mat = sdrep$par.fixed[idx_sel],
                    V_mat  = sdrep$cov.fixed[idx_sel, idx_sel])
    out$parList <- tryCatch(obj$env$parList(par = obj$env$last.par.best),
                            error = function(e) NULL)
  }
  out
}

# ------------------------------------------------------------------------------
# 3. Retrospective runs (peel 0 to max_peel)
#    prior_for(p) returns the selectivity prior for peel p (NULL for Total)
#    Peels 1+ start from the peel 0 estimates; a failed fit is refitted
#    from the initial values.
# ------------------------------------------------------------------------------
#    override : settings changed for specific peels only, e.g.
#               list("2" = list(CV_cpue = 0.15), "3" = list(CV_cpue = 0.15))
run_retrospective <- function(region, set, dll, max_peel = MAX_PEEL,
                              prior_for = function(p) NULL, override = NULL) {
  cat("\n=========== RETROSPECTIVE :", region, "===========\n")
  peels <- vector("list", max_peel + 1)
  names(peels) <- paste0("peel", 0:max_peel)
  
  for (p in 0:max_peel) {
    set_p <- set
    if (!is.null(override[[as.character(p)]]))
      set_p <- modifyList(set, override[[as.character(p)]])
    
    start <- if (p == 0) NULL else peels[["peel0"]]$parList
    res   <- fit_peel(region, set_p, p, dll, prior_for(p), start)
    if (!res$ok && !is.null(start)) {
      alt <- fit_peel(region, set_p, p, dll, prior_for(p), start = NULL)
      if (alt$ok) res <- alt
    }
    res$CV_yield <- set_p$CV_yield
    res$CV_cpue  <- set_p$CV_cpue
    peels[[p + 1]] <- res
    cat(sprintf("  peel %d  [%d to %d, %2d yr] : %s\n", p, START_YEAR,
                START_YEAR + res$ny - 1, res$ny, if (res$ok) "OK" else "*** CHECK ***"))
  }
  
  list(region = region, peels = peels)
}

# ------------------------------------------------------------------------------
# 4. Convergence check for every peel
#    pass = convergence 0, positive-definite Hessian, max |gradient| < grad_tol,
#           no estimate on a bound, no missing standard error,
#           no fixed-effect standard error > se_tol (e.g. logR0)
# ------------------------------------------------------------------------------
check_retro <- function(retro, grad_tol = 1e-2, se_tol = 2.0) {
  tab <- do.call(rbind, lapply(retro$peels, function(x) {
    big <- if (is.null(x$se_fixed)) NA_character_ else
      paste(names(x$se_fixed)[!is.na(x$se_fixed) & x$se_fixed > se_tol], collapse = ", ")
    data.frame(
      region        = retro$region,
      peel          = x$peel,
      terminal_year = START_YEAR + x$ny - 1,
      CV_yield      = x$CV_yield,
      CV_cpue       = x$CV_cpue,
      convergence   = x$convergence,
      pdHess        = x$pdHess,
      max_grad      = signif(x$max_grad, 3),
      bound_hit     = x$bound_hit,
      na_se         = x$na_se,
      large_se      = big,
      stringsAsFactors = FALSE)
  }))
  rownames(tab) <- NULL
  tab$pass <- with(tab, !is.na(convergence) & convergence == 0 & pdHess &
                     !is.na(max_grad) & max_grad < grad_tol &
                     !is.na(bound_hit) & bound_hit == "" &
                     !is.na(na_se) & na_se == "" &
                     !is.na(large_se) & large_se == "")
  tab
}

# Fixed-effect estimates and SEs of one peel (to see which SE is large)
se_table <- function(retro, peel) {
  x <- retro$peels[[peel + 1]]$se_fixed
  if (is.null(x)) return(NULL)
  round(data.frame(SE = x), 4)
}

# nlminb messages of the peels that did not pass
fail_detail <- function(retro, check_tab) {
  bad <- check_tab$peel[!check_tab$pass]
  if (length(bad) == 0) { cat("All peels passed:", retro$region, "\n"); return(invisible(NULL)) }
  for (p in bad) cat(sprintf("  %s peel %d : %s\n", retro$region, p,
                             retro$peels[[p + 1]]$message))
}

# ------------------------------------------------------------------------------
# 5. Mohn's rho (Mohn 1999): mean relative difference at each peel's terminal year
# ------------------------------------------------------------------------------
mohns_rho <- function(retro, quantities = c("Rec", "SSB", "Ft")) {
  full     <- retro$peels[["peel0"]]
  max_peel <- length(retro$peels) - 1
  if (!full$ok) warning("Full model (peel 0) did not converge: ", retro$region)
  
  rel <- sapply(quantities, function(q) sapply(1:max_peel, function(p) {
    pk <- retro$peels[[p + 1]]
    if (!pk$ok || is.null(pk$series)) return(NA_real_)
    t <- pk$ny
    (pk$series[[q]][t] - full$series[[q]][t]) / full$series[[q]][t]
  }))
  rel <- matrix(rel, nrow = max_peel, dimnames = list(NULL, quantities))
  
  by_peel <- data.frame(peel = 1:max_peel,
                        terminal_year = START_YEAR + nyrs - (1:max_peel) - 1,
                        rel, check.names = FALSE)
  rho <- colMeans(rel, na.rm = TRUE)
  
  cat("\n--- Mohn's rho :", retro$region, "---\n")
  print(round(by_peel, 4), row.names = FALSE)
  print(round(rho, 4))
  
  list(region = retro$region, by_peel = by_peel, rho = rho)
}
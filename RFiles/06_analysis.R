library(fixest)

# Parameters
BOOT_B    <- 9999                           # bootstrap replications
BOOT_SEED <- 2003                           # seed of the bootstrap
PRE_BINS  <- list("1990-1993" = 1990:1993, "1994-1997" = 1994:1997, "1998-2001" = 1998:2001)   # bins of the pre-period
BIN_LAB   <- names(PRE_BINS)
bin_vars  <- paste0("bin_", gsub("-", "_", BIN_LAB))

# load data
panel <- readRDS(file.path(P$data, "panel_region_year.rds"))
panel <- panel[order(panel$region18, panel$year), ]
G <- length(unique(panel$region18))         # clusters
N <- nrow(panel)

pre          <- panel$year < POST_YEAR
sd_pfpr      <- sd(panel$pfpr2001[panel$year == YEAR_MIN])                         # SD across the 18 units
tfr_pre_mean <- weighted.mean(panel$tfr[pre], panel$regweight[pre])                # weighted mean TFR 1990-2002
crit_t       <- qt(0.975, G - 1)                                                   # 5 % two-sided, t(17)


################################################################################
################################################################################
# Equation (1) and the wild cluster bootstrap
################################################################################
################################################################################

# equation (1) in levels and logs
m_lev <- feols(tfr    ~ pfpr_post | region18 + year, panel, weights = ~regweight, cluster = ~region18)
m_log <- feols(ln_tfr ~ pfpr_post | region18 + year, panel, weights = ~regweight, cluster = ~region18)

# wild cluster bootstrap, null imposed, Rademacher weights by region
FE <- model.matrix(~ factor(region18) + factor(year), panel)         # intercept, region and year dummies
wild_boot <- function(model, params, B = BOOT_B, seed = BOOT_SEED) {
  X    <- cbind(model.matrix(model, type = "rhs"), FE)
  y    <- as.numeric(model.matrix(model, type = "lhs"))
  j    <- match(params, colnames(X));  q <- length(j)
  K    <- degrees_freedom(model, type = "k")
  w    <- panel$regweight;  cl <- panel$region18
  sw   <- sqrt(w)
  Xw   <- X * sw;  yw <- y * sw
  Q_R  <- qr.Q(qr(Xw[, -j, drop = FALSE]))
  Xt   <- Xw[, j, drop = FALSE] - Q_R %*% crossprod(Q_R, Xw[, j, drop = FALSE])
  XtX_inv <- solve(crossprod(Xt))
  u_R  <- yw - Q_R %*% crossprod(Q_R, yw)                            # residuals under the null
  adj  <- G / (G - 1) * (N - 1) / (N - K)                            # small-sample factor
  cl_stat <- function(e) {
    b <- XtX_inv %*% crossprod(Xt, e)
    S <- rowsum(Xt * as.numeric(e - Xt %*% b), cl)
    V <- adj * XtX_inv %*% crossprod(S) %*% XtX_inv
    wald <- tryCatch(as.numeric(crossprod(b, solve(V, b))), error = function(err) NA_real_)
    list(b = as.numeric(b), se = sqrt(diag(V)), wald = wald, S = S)
  }
  est <- cl_stat(u_R)
  stopifnot(max(abs(est$b  / coef(model)[params] - 1)) < 1e-8,
            max(abs(est$se / se(model)[params]   - 1)) < 1e-6,
            is.finite(est$wald))
  set.seed(seed)
  t_star <- numeric(B);  w_star <- numeric(B)
  if (q == 1) { a0 <- a1 <- numeric(B);  S0 <- S1 <- matrix(0, B, G) }
  for (b in seq_len(B)) {
    s   <- sample(c(-1, 1), G, replace = TRUE)[match(cl, sort(unique(cl)))]   # one coin per region
    u_s <- s * u_R
    e_s <- u_s - Q_R %*% crossprod(Q_R, u_s)
    bs  <- cl_stat(e_s)
    t_star[b] <- bs$b[1] / bs$se[1];  w_star[b] <- bs$wald
    if (q == 1) {
      x_s <- s * Xt
      bx  <- cl_stat(x_s - Q_R %*% crossprod(Q_R, x_s))
      a0[b] <- bs$b;  a1[b] <- bx$b;  S0[b, ] <- bs$S;  S1[b, ] <- bx$S
    }
  }
  n_fail <- sum(!is.finite(w_star))
  if (n_fail > 0) warning(sprintf("%d of %d bootstrap draws dropped (singular covariance) for %s", n_fail, B, paste(params, collapse = ", ")))
  t_hat     <- est$b[1] / est$se[1]
  crit_boot <- as.numeric(quantile(abs(t_star), 0.95))
  ci_boot   <- c(NA_real_, NA_real_)
  if (q == 1) {                                                      # 95 % interval by test inversion
    p_at <- function(b0) {
      ts <- (a0 - b0 * a1) / (sqrt(adj * rowSums((S0 - b0 * S1)^2)) * XtX_inv[1])
      mean(abs(ts) >= abs((est$b - b0) / est$se) * (1 - 1e-10), na.rm = TRUE)
    }
    ties <- mean(abs(abs(t_star / t_hat) - 1) < 1e-8, na.rm = TRUE)
    stopifnot(abs(p_at(0) - mean(w_star >= est$wald, na.rm = TRUE)) <= ties + 2 / B)
    bound <- function(dir) {
      d <- est$se;  inner <- est$b
      while (p_at(est$b + dir * d) >= 0.05) { inner <- est$b + dir * d;  d <- 2 * d;  stopifnot(d < 1e6 * est$se) }
      uniroot(function(b0) p_at(b0) - 0.05, sort(c(inner, est$b + dir * d)), tol = est$se * 1e-8)$root
    }
    ci_boot <- c(bound(-1), bound(1))
  }
  list(beta = est$b[1], se = est$se[1], t = t_hat, K = K, q = q,
       F = est$wald / q, p_F = pf(est$wald / q, q, G - 1, lower.tail = FALSE),
       p_t = 2 * pt(-abs(t_hat), G - 1),
       p_boot = mean(w_star >= est$wald, na.rm = TRUE),
       crit_boot = crit_boot, n_fail = n_fail,
       ci_t    = est$b[1] + c(-1, 1) * crit_t    * est$se[1],
       ci_boot = ci_boot,
       B = B)
}
wb_lev <- wild_boot(m_lev, "pfpr_post");  wb_lev$outcome <- "TFR (levels)"
wb_log <- wild_boot(m_log, "pfpr_post");  wb_log$outcome <- "log TFR"


################################################################################
# Table 2
row3 <- function(wb) {
  lev <- wb$outcome == "TFR (levels)"
  pct10 <- if (lev) 100 * 10 * wb$beta / tfr_pre_mean else 100 * (exp(10 * wb$beta) - 1)
  data.frame(
    outcome            = wb$outcome,
    coef_per_pp        = wb$beta,
    se_cluster         = wb$se,
    t                  = wb$t,
    p_t17              = wb$p_t,
    p_wild_bootstrap   = wb$p_boot,
    ci95_t17_low       = wb$ci_t[1],    ci95_t17_high  = wb$ci_t[2],
    ci95_boot_low      = wb$ci_boot[1], ci95_boot_high = wb$ci_boot[2],
    crit_t17           = crit_t,
    crit_bootstrap     = wb$crit_boot,
    coef_per_10pp      = 10 * wb$beta,
    se_per_10pp        = 10 * wb$se,
    coef_per_sd_pfpr   = sd_pfpr * wb$beta,
    se_per_sd_pfpr     = sd_pfpr * wb$se,
    effect_per_10pp_pct = pct10,
    n_obs = N, n_clusters = G, region_fe = "yes", year_fe = "yes", weights = "regional sample size (sum of v005/1e6)",
    bootstrap = sprintf("wild cluster, null imposed, Rademacher, B = %d", wb$B))
}
tab3 <- rbind(row3(wb_lev), row3(wb_log))
num  <- vapply(tab3, is.numeric, logical(1))
tab3[num] <- lapply(tab3[num], signif, 4)
write.csv(tab3, file.path(P$output, "06_table3_baseline.csv"), row.names = FALSE)
################################################################################

################################################################################
# Figure 2, coefficients of equation (2) (drawn by 06c)
fit_fe <- function(y, rhs) feols(as.formula(paste(y, "~", rhs, "| region18 + year")), panel,
                                 weights = ~regweight, cluster = ~region18)
es_fit <- function(y, ref) fit_fe(y, sprintf("i(year, pfpr2001, ref = %d)", ref))
es <- list(lev_2002 = es_fit("tfr", 2002), log_2002 = es_fit("ln_tfr", 2002),
           lev_2001 = es_fit("tfr", 2001), log_2001 = es_fit("ln_tfr", 2001))
es_table <- function(m, outcome, ref) {
  ct  <- coeftable(m)
  yr  <- as.integer(sub("year::([0-9]+):pfpr2001", "\\1", rownames(ct)))
  out <- data.frame(outcome = outcome, reference_year = ref, year = yr, coef_per_pp = ct[, "Estimate"],
                    se_cluster = ct[, "Std. Error"], t = ct[, "t value"], p_t17 = ct[, "Pr(>|t|)"])
  out <- rbind(out, data.frame(outcome = outcome, reference_year = ref, year = ref, coef_per_pp = 0,
                               se_cluster = 0, t = NA, p_t17 = NA))
  out <- out[order(out$year), ]
  out$ci95_low  <- out$coef_per_pp - crit_t * out$se_cluster
  out$ci95_high <- out$coef_per_pp + crit_t * out$se_cluster
  out$coef_per_10pp <- 10 * out$coef_per_pp
  out$period <- ifelse(out$year < POST_YEAR, "lead (pre-2003)", "lag (2003 and later)")
  rownames(out) <- NULL
  out
}
es_tab <- rbind(es_table(es$lev_2002, "TFR (levels)", 2002), es_table(es$log_2002, "log TFR", 2002),
                es_table(es$lev_2001, "TFR (levels)", 2001), es_table(es$log_2001, "log TFR", 2001))
es_out <- es_tab
es_out[sapply(es_out, is.numeric) & names(es_out) != "year"] <-
  lapply(es_out[sapply(es_out, is.numeric) & names(es_out) != "year"], signif, 4)
write.csv(es_out, file.path(P$output, "06_eventstudy_coefficients.csv"), row.names = FALSE)
################################################################################

################################################################################
# Table D.1
panel$trend_pre <- panel$pfpr2001 * (panel$year - REF_YEAR) * as.integer(pre)            # linear pre-trend
for (k in seq_along(PRE_BINS)) panel[[bin_vars[k]]] <- panel$pfpr2001 * as.integer(panel$year %in% PRE_BINS[[k]])
lags_only <- sprintf("i(year, pfpr2001, ref = %d:%d)", YEAR_MIN, REF_YEAR)             # years 2003-2021 only

test_row <- function(model, outcome, ref, params, what) {           # one coefficient: t test; several: joint Wald test
  wb <- wild_boot(model, params)
  data.frame(outcome = outcome, reference_year = ref, test = what,
             coef_per_pp = if (wb$q == 1) wb$beta else NA, se_cluster = if (wb$q == 1) wb$se else NA,
             stat = if (wb$q == 1) wb$t else wb$F, df1 = wb$q, df2 = G - 1,
             p_cluster = if (wb$q == 1) wb$p_t else wb$p_F, p_wild_bootstrap = wb$p_boot)
}
lead_names <- function(m, ref) grep(paste0("year::(", paste(setdiff(YEAR_MIN:2002, ref), collapse = "|"), "):"),
                                    names(coef(m)), value = TRUE)
pretrend <- NULL
for (o in c("TFR (levels)", "log TFR")) {
  yname   <- if (o == "TFR (levels)") "tfr" else "ln_tfr"
  m2002   <- if (o == "TFR (levels)") es$lev_2002 else es$log_2002
  m2001   <- if (o == "TFR (levels)") es$lev_2001 else es$log_2001
  m_bin   <- fit_fe(yname, paste(c(bin_vars, lags_only), collapse = " + "))
  m_trend <- fit_fe(yname, paste("trend_pre", lags_only, sep = " + "))
  pretrend <- rbind(pretrend,
    test_row(m2002, o, 2002, lead_names(m2002, 2002), "joint: 12 leads 1990-2001 = 0 (ref. 2002)"),
    test_row(m2001, o, 2001, lead_names(m2001, 2001), "joint: 12 leads 1990-2000, 2002 = 0 (ref. 2001)"),
    do.call(rbind, lapply(seq_along(PRE_BINS), function(k)
      test_row(m_bin, o, 2002, bin_vars[k], paste0("binned lead: PfPR x 1[", BIN_LAB[k], "]")))),
    test_row(m_bin, o, 2002, bin_vars, "joint: 3 binned leads = 0"),
    test_row(m_trend, o, 2002, "trend_pre", "linear pre-trend: PfPR x (year - 2002), 1990-2002 (per year and pp)"))
}
pretrend[sapply(pretrend, is.numeric)] <- lapply(pretrend[sapply(pretrend, is.numeric)], signif, 4)
rownames(pretrend) <- NULL
write.csv(pretrend, file.path(P$output, "06_pretrend_tests.csv"), row.names = FALSE)
################################################################################

############################################################
# Simulation effect recovery
############################################################

Rcpp::sourceCpp(file.path("src", "simulation_quadrature.cpp"))
jacobi <- matrix(0, 32L, 32L)
i <- seq_len(31L)
jacobi[cbind(i, i + 1L)] <- sqrt(i)
jacobi[cbind(i + 1L, i)] <- sqrt(i)
eig <- eigen(jacobi, symmetric = TRUE)
nodes <- eig$values
weights <- eig$vectors[1L, ]^2
stopifnot(abs(sum(weights) - 1) < 1e-12)
probability_table <- quadrature_probability_table(nodes, weights)
covariates <- c("GENC", "ETHNIC", "OWNROOM", "PRIOR_ACQ")
effect_names <- c("NDE0", "NDE1", "NIE0", "NIE1", "TE")

effect_draws <- function(r00, r10, r01, r11) {
  list(NDE0 = r10 - r00, NDE1 = r11 - r01, NIE0 = r01 - r00,
       NIE1 = r11 - r10, TE = r11 - r00)
}

interval_summary <- function(x) {
  interval <- as.numeric(HDInterval::hdi(x, credMass = 0.95))
  c(estimate = mean(x), posterior_sd = sd(x), lower_95_hdi = interval[1L],
    upper_95_hdi = interval[2L], probability_positive = mean(x > 0))
}

evaluate_simulation <- function(row, observed, fitted, rho = rho_grid) {
  obs <- observed
  fit <- fitted$result
  ids <- seq_len(nrow(fit$theta))
  B <- length(ids)
  classrooms <- obs$classrooms
  K <- length(classrooms)
  H <- length(rho)
  rho_zero <- which(rho == 0)
  stopifnot(length(rho_zero) == 1L, all(is.finite(fit$phi)), all(fit$phi > 0),
            isFALSE(fitted$hyper$truth_used_for_fitting),
            identical(fitted$hyper$cutpoint_policy, "fixed_standard_normal_quartiles"),
            max(abs(sweep(fit$cutpoints, 2L, qnorm(c(.25, .5, .75)), "-"))) < 1e-12)

  sd_m <- 1 / sqrt(fit$phi[ids])
  logistic_sd <- pi / sqrt(3)
  # The correlated-disturbance adjustment enters the mixed exposure regimes.
  lambda <- outer(logistic_sd / sd_m, rho / sqrt(1 - rho^2))
  r00 <- r11 <- numeric(B)
  r10 <- r01 <- matrix(0, B, H)
  baseline_rows <- vector("list", K)
  max_error <- 0
  fallback <- 0L
  for (k in seq_len(K)) {
    classroom <- classrooms[[k]]
    pairs <- which(upper.tri(classroom$A_sim) & !is.na(classroom$A_sim) & !is.na(classroom$Y_sim),
                   arr.ind = TRUE)
    C <- do.call(cbind, lapply(classroom$C[covariates], function(x) x[pairs]))
    u <- fit$U[[k]][ids, , , drop = FALSE]
    ui <- pairs[, 1L]
    uj <- pairs[, 2L]
    gram <- u[, ui, 1L] * u[, uj, 1L] + u[, ui, 2L] * u[, uj, 2L]
    nu <- fit$alpha[ids, k] + gram + fit$beta[ids, seq_len(4L)] %*% t(C)
    theta_k <- fit$theta_k[ids, k, ]
    eta <- theta_k[, 1L] + theta_k[, 4:7] %*% t(C) + theta_k[, 3L] * nu
    mediated <- theta_k[, 3L] * fit$delta[ids, k]
    adjustment <- fit$delta[ids, k] * lambda
    shifts <- cbind(0, theta_k[, 2L] + adjustment, mediated - adjustment, theta_k[, 2L] + mediated)
    # Interpolate integrated probabilities, with direct integration outside the grid.
    q <- quadrature_class_risks(t(eta), t(shifts), theta_k[, 3L] * sd_m, probability_table, nodes, weights)
    max_error <- max(max_error, q$max_interpolation_error)
    fallback <- fallback + q$direct_draws
    risks <- q$risks
    rows10 <- risks[, 1L + seq_len(H), drop = FALSE]
    rows01 <- risks[, 1L + H + seq_len(H), drop = FALSE]
    end <- ncol(risks)
    eff <- effect_draws(risks[, 1L], rows10[, rho_zero], rows01[, rho_zero], risks[, end])
    stats <- t(vapply(eff, interval_summary, numeric(5L)))
    truth <- obs$truth$effects$class[k, effect_names]
    baseline_rows[[k]] <- data.frame(
      case_id = row$case_id, profile = row$profile, zi_target = row$zi_percent / 100,
      realized_zi = obs$sim_metadata$realized_structural_zero_probability,
      replication = row$replication, level = "class", class_index = k,
      effect = effect_names, true = as.numeric(truth), stats,
      bias = stats[, "estimate"] - truth,
      truth_in_95_hdi = stats[, "lower_95_hdi"] <= truth & truth <= stats[, "upper_95_hdi"],
      interval_excludes_zero = stats[, "lower_95_hdi"] > 0 | stats[, "upper_95_hdi"] < 0,
      row.names = NULL
    )
    r00 <- r00 + risks[, 1L] / K
    r10 <- r10 + rows10 / K
    r01 <- r01 + rows01 / K
    r11 <- r11 + risks[, end] / K
  }
  if (max_error >= 5e-9) stop(sprintf("Case %d quadrature interpolation discrepancy: %.17g", row$case_id, max_error))
  curves <- effect_draws(r00, r10, r01, r11)
  sensitivity <- do.call(rbind, lapply(seq_len(H), function(j) {
    by_effect <- lapply(curves, function(x) if (is.matrix(x)) x[, j] else x)
    stats <- t(vapply(by_effect, interval_summary, numeric(5L)))
    data.frame(case_id = row$case_id, profile = row$profile, zi_target = row$zi_percent / 100,
               replication = row$replication, rho = rho[j], effect = effect_names, stats,
               hdi_contains_zero = stats[, "lower_95_hdi"] <= 0 & stats[, "upper_95_hdi"] >= 0,
               row.names = NULL)
  }))
  te <- r11 - r00
  decomposition <- max(abs(curves$NDE0 + curves$NIE1 - te), abs(curves$NDE1 + curves$NIE0 - te))
  stopifnot(decomposition < 1e-12, all(is.finite(sensitivity$estimate)))
  list(baseline = do.call(rbind, baseline_rows), sensitivity = sensitivity,
       audit = data.frame(case_id = row$case_id, draws = B, classrooms = K,
                          rho_levels = H, max_interpolation_error = max_error,
                          direct_fallback_draws = fallback, max_decomposition_error = decomposition))
}

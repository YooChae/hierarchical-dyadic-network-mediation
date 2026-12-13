############################################################
# Posterior g-computation
############################################################

Rcpp::sourceCpp(file.path("src", "recens_quadrature.cpp"))

normal_hermite_rule <- function(order) {
  jacobi <- matrix(0, order, order)
  i <- seq_len(order - 1L)
  jacobi[cbind(i, i + 1L)] <- sqrt(i)
  jacobi[cbind(i + 1L, i)] <- sqrt(i)
  eig <- eigen(jacobi, symmetric = TRUE)
  list(nodes = eig$values, weights = eig$vectors[1L, ]^2)
}

normal_trapezoid_rule <- function(scale, refinement) {
  half_count <- ceiling(9 / min(0.45, 0.75 / abs(scale))) * refinement
  step <- 9 / half_count
  nodes <- seq.int(-half_count, half_count) * step
  weights <- dnorm(nodes) * step
  endpoints <- c(1L, length(weights))
  weights[endpoints] <- weights[endpoints] / 2
  list(nodes = nodes, weights = weights)
}

hermite <- normal_hermite_rule(32L)
hermite_refined <- normal_hermite_rule(64L)
stopifnot(abs(sum(hermite$weights) - 1) < 1e-12,
          abs(sum(hermite$weights * hermite$nodes^2) - 1) < 1e-12)

quadrature_risks <- function(eta, shifts, scale, check_resolution) {
  # Use a finer normal grid when the logit scale is too large for Gauss-Hermite.
  use_hermite <- abs(scale) <= 1.25
  rule <- if (use_hermite) hermite else normal_trapezoid_rule(scale, 1L)
  risks <- integrate_probabilities(eta, shifts, scale, rule$nodes, rule$weights)
  error <- 0
  if (check_resolution || abs(scale) > 5) {
    fine <- if (use_hermite) hermite_refined else normal_trapezoid_rule(scale, 2L)
    fine_risks <- integrate_probabilities(eta, shifts, scale, fine$nodes, fine$weights)
    error <- max(abs(risks - fine_risks))
  }
  list(risks = risks, error = error)
}

effects_from_risks <- function(risks) {
  cbind(NDE0 = risks[, 2L] - risks[, 1L],
        NDE1 = risks[, 4L] - risks[, 3L],
        NIE0 = risks[, 3L] - risks[, 1L],
        NIE1 = risks[, 4L] - risks[, 2L],
        TE = risks[, 4L] - risks[, 1L])
}

recens_gcomp <- function(classrooms, fits, rhos = rho_grid) {
  K <- length(classrooms)
  B <- sum(vapply(fits, function(fit) nrow(fit$theta), integer(1L)))
  idx <- lapply(classrooms, function(classroom) {
    which(upper.tri(classroom$A_drink) & !is.na(classroom$A_drink) & !is.na(classroom$Y_drink),
          arr.ind = TRUE)
  })
  covariates <- c("GENC", "ETHNIC", "OWNROOM", "PRIOR_ACQ")
  C <- Map(function(classroom, pairs) {
    do.call(cbind, lapply(classroom$C[covariates], function(x) x[pairs]))
  }, classrooms, idx)
  C_upper <- do.call(rbind, C)
  dyad_counts <- vapply(idx, nrow, integer(1L))
  H <- length(rhos)
  rho_zero <- which.min(abs(rhos))
  rho_labels <- sprintf("%.1f", rhos)
  risk_names <- c("r00", "r10", "r01", "r11")
  effect_names <- colnames(effects_from_risks(matrix(0, 1, 4)))
  groups <- c("Upper", sprintf("Class %02d", seq_len(K)), "Equal-class")
  risk_draws <- array(NA_real_, c(B, 4L, K + 2L),
                              dimnames = list(NULL, risk_names, groups))
  rho_draws <- array(NA_real_, c(B, length(effect_names), H),
                             dimnames = list(NULL, effect_names, rho_labels))

  class_risk_matrix <- function(risks) {
    cbind(r00 = risks[1L], r10 = risks[1L + seq_len(H)],
          r01 = risks[1L + H + seq_len(H)], r11 = risks[length(risks)])
  }

  quadrature_check <- 0
  draw <- 0L
  for (fit in fits) {
    stopifnot(length(fit$U) == K,
              all(is.finite(fit$phi)), all(fit$phi > 0))
    for (b in seq_len(nrow(fit$theta))) {
      draw <- draw + 1L
      refine <- draw %% 10L == 0L
      sd_m <- 1 / sqrt(fit$phi[b])
      # rho shifts the logit only when the exposure regimes differ.
      lambda <- rhos * pi / (sd_m * sqrt(3 * (1 - rhos^2)))
      means <- vector("list", K)
      equal_class_risks <- matrix(0, H, 4L)
      for (k in seq_len(K)) {
        pairs <- idx[[k]]
        U <- fit$U[[k]][b, , ]
        gram <- rowSums(U[pairs[, 1L], , drop = FALSE] * U[pairs[, 2L], , drop = FALSE])
        nu <- fit$alpha[b, k] + gram + drop(C[[k]] %*% fit$beta[b, seq_len(4L)])
        theta_k <- fit$theta_k[b, k, ]
        delta <- fit$delta[b, k]
        eta <- theta_k[1L] + drop(C[[k]] %*% theta_k[4:7]) + theta_k[3L] * nu
        mediated <- theta_k[3L] * delta
        adjustment <- lambda * delta
        shifts <- c(0, theta_k[2L] + adjustment, mediated - adjustment,
                    theta_k[2L] + mediated)

        q <- quadrature_risks(eta, shifts, theta_k[3L] * sd_m, refine)
        quadrature_check <- max(quadrature_check, q$error)
        risks <- class_risk_matrix(q$risks)
        risk_draws[draw, , k + 1L] <- risks[rho_zero, ]
        equal_class_risks <- equal_class_risks + risks / K

        means[[k]] <- nu
      }

      # Standardize upper-level coefficients over all outcome dyads.
      theta_upper <- fit$theta[b, ]
      eta <- theta_upper[1L] + drop(C_upper %*% theta_upper[4:7]) +
        theta_upper[3L] * unlist(means, use.names = FALSE)
      mediated <- theta_upper[3L] * fit$mu_delta[b]
      upper_shifts <- c(0, theta_upper[2L], mediated, theta_upper[2L] + mediated)
      q <- quadrature_risks(eta, upper_shifts, theta_upper[3L] * sd_m, refine)
      quadrature_check <- max(quadrature_check, q$error)
      risk_draws[draw, , 1L] <- q$risks
      risk_draws[draw, , K + 2L] <- equal_class_risks[rho_zero, ]
      rho_draws[draw, , ] <- t(effects_from_risks(equal_class_risks))
    }
  }

  draws_to_effects <- function(risks) {
    values <- lapply(seq_along(groups), function(g) effects_from_risks(risks[, , g]))
    array(unlist(values), c(B, length(effect_names), length(groups)),
          dimnames = list(NULL, effect_names, groups))
  }
  effect_draws <- draws_to_effects(risk_draws)
  validation <- c(
    quadrature_refinement = quadrature_check,
    rho_zero = max(abs(rho_draws[, , rho_zero] - effect_draws[, , K + 2L])),
    rho_TE_invariance = max(abs(sweep(matrix(rho_draws[, "TE", ], nrow = B), 1L,
                                     rho_draws[, "TE", rho_zero], "-"))),
    rho_decomposition = max(abs(rho_draws[, "NDE0", ] + rho_draws[, "NIE1", ] -
                                  rho_draws[, "TE", ]))
  )
  stopifnot(draw == B, all(is.finite(risk_draws)), all(is.finite(rho_draws)),
            validation["quadrature_refinement"] < 1e-6,
            all(validation[names(validation) != "quadrature_refinement"] < 1e-12))

  summarize_draws <- function(x) {
    interval <- as.numeric(HDInterval::hdi(x, credMass = 0.95))
    c(mean = mean(x), lower = interval[1L], upper = interval[2L], probability_positive = mean(x > 0))
  }

  baseline <- do.call(rbind, lapply(seq_along(groups), function(g) {
    x <- cbind(risk_draws[, , g], effect_draws[, , g])
    stats <- t(apply(x, 2L, summarize_draws))
    data.frame(group = groups[g], quantity = rownames(stats),
               unit = ifelse(rownames(stats) %in% risk_names, "percent", "percentage points"),
               mean_integrated = 100 * stats[, "mean"],
               lower_integrated = 100 * stats[, "lower"],
               upper_integrated = 100 * stats[, "upper"],
               probability_positive = stats[, "probability_positive"], row.names = NULL)
  }))
  sensitivity <- do.call(rbind, lapply(seq_along(rhos), function(h) {
    stats <- t(apply(rho_draws[, , h], 2L, summarize_draws))
    data.frame(rho = rhos[h], effect = rownames(stats),
               mean_integrated = 100 * stats[, "mean"],
               lower_integrated = 100 * stats[, "lower"],
               upper_integrated = 100 * stats[, "upper"], row.names = NULL)
  }))
  list(risks = risk_draws, effects = effect_draws, sensitivity = rho_draws,
       rho = rhos, dyad_counts = dyad_counts, validation = validation,
       baseline = baseline, sensitivity_summary = sensitivity)
}

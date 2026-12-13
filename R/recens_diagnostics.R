############################################################
# Outcome checks and upper-level sensitivity
############################################################

Rcpp::sourceCpp(file.path("src", "recens_sensitivity.cpp"))

legendre <- function(order) {
  jacobi <- matrix(0, order, order)
  i <- seq_len(order - 1L)
  step <- i / sqrt(4 * i^2 - 1)
  jacobi[cbind(i, i + 1L)] <- step
  jacobi[cbind(i + 1L, i)] <- step
  eig <- eigen(jacobi, symmetric = TRUE)
  list(nodes = eig$values, weights = 2 * eig$vectors[1L, ]^2)
}

interval_rule <- legendre(24L)
interval_fine <- legendre(48L)

normal_rule <- function(scale, refine = FALSE) {
  if (abs(scale) <= 1.25) return(if (refine) hermite_refined else hermite)
  normal_trapezoid_rule(scale, if (refine) 2L else 1L)
}

groups <- c("Unexposed", "Exposed", "Lost", "None", "New", "Kept")
pooled_counts <- function(a, d, y) {
  list(n = tabulate(c(a + 1L, d + 4L), nbins = length(groups)),
       events = tabulate(c(a[y == 1L] + 1L, d[y == 1L] + 4L), nbins = length(groups)))
}

recens_diagnostics <- function(classrooms, fits, baseline, out) {
  save_table <- function(name, data) write_table(data, file.path(out, paste0(name, ".csv")))
  class_labels <- sprintf("Class %02d", seq_along(classrooms))
  covariates <- c("GENC", "ETHNIC", "OWNROOM", "PRIOR_ACQ")
  dyads <- lapply(classrooms, function(x) {
    idx <- which(upper.tri(x$D), arr.ind = TRUE)
    C <- do.call(cbind, lapply(x$C[covariates], function(value) value[idx]))
    D <- x$D[idx]
    a_m <- x$A_all[idx]
    a_m[is.na(a_m)] <- 0
    a_y <- x$A_drink[idx]
    y <- x$Y_drink[idx]
    in_outcome <- which(!is.na(y) & !is.na(a_y))
    y[is.na(a_y)] <- NA_real_
    none <- which(D == 0L)
    stopifnot(all(D %in% -1:2), all(a_m %in% 0:1),
              all(a_y[in_outcome] == a_m[in_outcome]), all(y[in_outcome] %in% 0:1),
              all(is.finite(C)), length(none) > 0L)
    list(idx = idx, C = C, W = cbind(1, C), D = D, a_m = a_m, a_y = a_y, y = y,
         in_outcome = in_outcome, none = none)
  })
  C_upper <- do.call(rbind, lapply(dyads, function(x) x$C[x$in_outcome, , drop = FALSE]))
  none_count <- vapply(dyads, function(x) length(x$none), integer(1L))
  outcome_count <- vapply(dyads, function(x) length(x$in_outcome), integer(1L))
  outcome_events <- vapply(dyads, function(x) sum(x$y[x$in_outcome]), numeric(1L))
  pooled_obs <- lapply(dyads, function(x) {
    o <- x$in_outcome
    pooled_counts(x$a_y[o], x$D[o], x$y[o])
  })
  observed_n <- c(outcome_count, Reduce(`+`, lapply(pooled_obs, `[[`, "n")))
  observed_event <- c(outcome_events, Reduce(`+`, lapply(pooled_obs, `[[`, "events")))
  B <- dim(baseline$risks)[1L]
  stopifnot(identical(outcome_count, baseline$dyad_counts))
  rho <- rho_grid
  pi_constant <- base::pi
  rho_zero <- which.min(abs(rho))
  rho_count <- length(rho)
  rho_risks <- array(NA_real_, c(B, 4L, rho_count),
    dimnames = list(NULL, c("r00", "r10", "r01", "r11"), sprintf("%.1f", rho)))
  pi_mean <- allocation <- expected_allocation <- matrix(NA_real_, B, length(classrooms))
  replicated_n <- replicated_event <- matrix(NA_integer_, B, length(observed_n))

  posterior_summary <- function(x) {
    interval <- as.numeric(HDInterval::hdi(x, credMass = .95))
    c(mean = mean(x), lower = interval[1L], upper = interval[2L], probability_positive = mean(x > 0))
  }

  seed <- 2026120701L
  set.seed(seed)
  rho_accuracy <- allocation_accuracy <- pi_replay <- 0
  draw <- 0L
  for (fit in fits) {
    stopifnot(all(fit$phi > 0),
              !any(c("S", "Z", "M") %in% names(fit)),
              all(fit$cutpoints[, 1L] == qnorm(.25)), all(fit$cutpoints[, 2L] == 0))
    for (b in seq_len(nrow(fit$theta))) {
      draw <- draw + 1L
      sd_m <- 1 / sqrt(fit$phi[b])
      validate <- draw %% 50L == 0L
      means_unexposed <- vector("list", length(classrooms))
      n_pooled <- events_pooled <- integer(length(groups))
      for (k in seq_along(classrooms)) {
        x <- dyads[[k]]
        U <- fit$U[[k]][b, , ]
        gram <- rowSums(U[x$idx[, 1L], , drop = FALSE] * U[x$idx[, 2L], , drop = FALSE])
        m0 <- fit$alpha[b, k] + gram + drop(x$C %*% fit$beta[b, ])
        mean_m <- m0 + fit$delta[b, k] * x$a_m
        theta_k <- fit$theta_k[b, k, ]
        pi <- plogis(drop(x$W %*% fit$gamma[b, ]) + fit$b_pi[b, k])
        pi_mean[draw, k] <- mean(pi)
        pi_replay <- max(pi_replay, abs(pi_mean[draw, k] - fit$pi_k[b, k]))

        # The allocation likelihood includes Y only for outcome dyads.
        eta <- theta_k[1L] + theta_k[2L] * x$a_m + drop(x$C %*% theta_k[4:7])
        zero <- x$none
        rule <- normal_rule(theta_k[3L] * sd_m)
        p <- structural_probabilities(pi[zero], mean_m[zero], (eta + theta_k[3L] * mean_m)[zero],
          x$y[zero], sd_m, theta_k[3L], fit$cutpoints[b, 1L], fit$cutpoints[b, 2L], rule$nodes,
          rule$weights, interval_rule$nodes, interval_rule$weights)
        stopifnot(all(is.finite(p)), all(p >= pi[zero] - 1e-12), all(p <= 1))
        expected_allocation[draw, k] <- mean(p)
        allocation[draw, k] <- mean(rbinom(length(p), 1L, p))
        if (validate) {
          fine <- normal_rule(theta_k[3L] * sd_m, refine = TRUE)
          checked <- structural_probabilities(pi[zero], mean_m[zero], (eta + theta_k[3L] * mean_m)[zero],
            x$y[zero], sd_m, theta_k[3L], fit$cutpoints[b, 1L], fit$cutpoints[b, 2L], fine$nodes,
            fine$weights, interval_fine$nodes, interval_fine$weights)
          allocation_accuracy <- max(allocation_accuracy, max(abs(p - checked)))
        }

        # The same replicated mediator generates both D and Y.
        o <- x$in_outcome
        means_unexposed[[k]] <- m0[o]
        M_rep <- rnorm(length(o), mean_m[o], sd_m)
        s_rep <- rbinom(length(o), 1L, pi[o])
        d_rep <- findInterval(M_rep, fit$cutpoints[b, ], left.open = TRUE) - 1L
        d_rep[s_rep == 1L] <- 0L
        y_rep <- rbinom(length(o), 1L, plogis(eta[o] + theta_k[3L] * M_rep))
        counts <- pooled_counts(x$a_y[o], d_rep, y_rep)
        n_pooled <- n_pooled + counts$n
        events_pooled <- events_pooled + counts$events
        replicated_n[draw, k] <- length(o)
        replicated_event[draw, k] <- sum(y_rep)
      }
      replicated_n[draw, length(classrooms) + seq_along(groups)] <- n_pooled
      replicated_event[draw, length(classrooms) + seq_along(groups)] <- events_pooled

      theta_upper <- fit$theta[b, ]
      eta <- theta_upper[1L] + drop(C_upper %*% theta_upper[4:7]) +
        theta_upper[3L] * unlist(means_unexposed, use.names = FALSE)
      mediator_shift <- theta_upper[3L] * fit$mu_delta[b]
      correction <- rho * pi_constant * fit$mu_delta[b] / (sd_m * sqrt(3 * (1 - rho^2)))
      shifts <- c(0, theta_upper[2L] + correction, mediator_shift - correction,
                  theta_upper[2L] + mediator_shift)
      rule <- normal_rule(theta_upper[3L] * sd_m)
      risks <- integrated_risks(eta, shifts, theta_upper[3L] * sd_m, rule$nodes, rule$weights)
      rho_risks[draw, , ] <- rbind(risks[1L], risks[1L + seq_len(rho_count)],
        risks[1L + rho_count + seq_len(rho_count)], tail(risks, 1L))
      if (validate) {
        fine <- normal_rule(theta_upper[3L] * sd_m, refine = TRUE)
        check <- integrated_risks(eta, shifts, theta_upper[3L] * sd_m, fine$nodes, fine$weights)
        rho_accuracy <- max(rho_accuracy, max(abs(risks - check)))
      }
    }
    message("Completed ", draw, " joint posterior draws")
  }

  effect_names <- c("NDE0", "NDE1", "NIE0", "NIE1", "TE")
  rho_effects <- array(NA_real_, c(B, length(effect_names), rho_count),
    dimnames = list(NULL, effect_names, dimnames(rho_risks)[[3L]]))
  for (i in seq_along(rho)) {
    risk <- rho_risks[, , i]
    rho_effects[, , i] <- cbind(risk[, 2L] - risk[, 1L], risk[, 4L] - risk[, 3L],
      risk[, 3L] - risk[, 1L], risk[, 4L] - risk[, 2L], risk[, 4L] - risk[, 1L])
  }
  baseline_risk_error <- max(abs(rho_risks[, , rho_zero] - baseline$risks[, , "Upper"]))
  baseline_effect_error <- max(abs(rho_effects[, , rho_zero] - baseline$effects[, , "Upper"]))
  te_error <- max(abs(sweep(rho_effects[, "TE", ], 1L, rho_effects[, "TE", rho_zero], "-")))
  decomposition_error <- max(abs(rho_effects[, "NDE0", ] + rho_effects[, "NIE1", ] - rho_effects[, "TE", ]))
  stopifnot(draw == B, all(is.finite(rho_effects)), pi_replay < 1e-12,
            baseline_risk_error < 1e-12, baseline_effect_error < 1e-12, te_error < 1e-12,
            decomposition_error < 1e-12, allocation_accuracy < 1e-6, rho_accuracy < 1e-6,
            all(replicated_event <= replicated_n),
            all(rowSums(replicated_n[, length(classrooms) + 1:2]) == sum(outcome_count)),
            all(rowSums(replicated_n[, length(classrooms) + 3:6]) == sum(outcome_count)),
            all(rowSums(replicated_event[, seq_along(classrooms)]) ==
                rowSums(replicated_event[, length(classrooms) + 3:6])))

  zero_rows <- do.call(rbind, lapply(seq_along(classrooms), function(k) {
    prob <- posterior_summary(pi_mean[, k])[1:3]
    fraction <- posterior_summary(allocation[, k])[1:3]
    data.frame(class = class_labels[k], class_id = names(classrooms)[k], n_network = length(dyads[[k]]$D),
      n_observed_none = none_count[k], probability_mean = prob[1L], probability_hdi_lower = prob[2L],
      probability_hdi_upper = prob[3L], allocation_mean = mean(expected_allocation[, k]),
      allocation_draw_mean = fraction[1L], allocation_hdi_lower = fraction[2L],
      allocation_hdi_upper = fraction[3L], row.names = NULL)
  }))
  save_table("additional_zero", zero_rows)

  group_types <- c(rep("Classroom", length(classrooms)), rep("Exposure", 2L), rep("Friendship transition", 4L))
  group_labels <- c(class_labels, groups)
  ppc <- do.call(rbind, lapply(seq_along(observed_n), function(g) {
    valid <- replicated_n[, g] > 0L
    rates <- replicated_event[valid, g] / replicated_n[valid, g]
    interval <- quantile(rates, c(.025, .975), names = FALSE)
    observed <- observed_event[g] / observed_n[g]
    data.frame(group_type = group_types[g], group = group_labels[g], observed_n = observed_n[g],
      observed_events = observed_event[g], observed_rate = observed, predicted_mean = mean(rates),
      predictive_lower = interval[1L], predictive_upper = interval[2L], n_replicates = B,
      n_undefined = sum(!valid), replicated_group_n_mean = mean(replicated_n[, g]),
      observed_in_interval = interval[1L] <= observed && observed <= interval[2L])
  }))

  save_table("outcome_ppc", ppc)

  effect_summary <- function(x) {
    chain <- matrix(x, ncol = length(fits))
    c(posterior_summary(x), rhat = posterior::rhat(chain), bulk_ess = posterior::ess_bulk(chain),
      tail_ess = posterior::ess_tail(chain))
  }

  class_diag <- do.call(rbind, lapply(class_labels, function(k) {
    value <- as.data.frame(t(apply(baseline$effects[, c("NDE0", "NIE1", "TE"), k], 2L, effect_summary)))
    data.frame(class = k, effect = rownames(value), value, row.names = NULL)
  }))
  save_table("class_effect_diagnostics", class_diag)

  rho_summary <- do.call(rbind, lapply(seq_along(rho), function(i) {
    value <- as.data.frame(t(apply(rho_effects[, , i], 2L, posterior_summary)))
    data.frame(rho = rho[i], effect = rownames(value), value, row.names = NULL)
  }))
  save_table("upper_rho", rho_summary)
  save_table("integration_checks", data.frame(rho_accuracy, allocation_accuracy, pi_replay,
    baseline_risk_error, baseline_effect_error, te_error, decomposition_error))
}

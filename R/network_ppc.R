############################################################
# Friendship-transition posterior predictive checks
############################################################

network_ppc <- function(classrooms, fits, n_draws_requested = 200L, seed = 2026082000L) {
  set.seed(seed)
  inv_logit <- function(x) 1 / (1 + exp(-x))
  cutpoints <- c(-Inf, qnorm(c(0.25, 0.50, 0.75)), Inf)
  category_values <- c(-1L, 0L, 1L, 2L)

  network_stats <- function(D) {
    idx <- upper.tri(D, diag = FALSE)
    vals <- D[idx]
    adj <- matrix(
      as.integer(D %in% c(1, 2)),
      nrow = nrow(D),
      ncol = ncol(D)
    )
    diag(adj) <- 0L
    degree <- rowSums(adj)
    denom <- sum(degree * (degree - 1))
    transitivity <- if (denom > 0) sum(diag(adj %*% adj %*% adj)) / denom else NA_real_
    c(
      prop_m1 = mean(vals == -1),
      prop_0 = mean(vals == 0),
      prop_1 = mean(vals == 1),
      prop_2 = mean(vals == 2),
      mean_w2_degree = mean(degree),
      transitivity_w2 = transitivity
    )
  }

  ndraw_available <- sum(vapply(fits, function(x) nrow(x$delta), integer(1L)))
  n_draws <- min(n_draws_requested, ndraw_available)
  draw_ids <- floor(((seq_len(n_draws) - 0.5) * ndraw_available) / n_draws) + 1L
  draw_ids <- pmin(ndraw_available, pmax(1L, draw_ids))
  chain_ends <- cumsum(vapply(fits, function(x) nrow(x$delta), integer(1L)))
  chain_ids <- findInterval(draw_ids - 1L, c(0L, chain_ends))
  local_ids <- draw_ids - c(0L, chain_ends)[chain_ids]
  observed_rows <- list()
  replicate_rows <- list()

  for (k in seq_along(classrooms)) {
    classroom <- classrooms[[k]]
    D <- classroom$D
    A <- classroom$A_all
    n <- nrow(D)
    idx <- which(upper.tri(D, diag = FALSE), arr.ind = TRUE)
    C_embed <- cbind(
      classroom$C$GENC[idx],
      classroom$C$ETHNIC[idx],
      classroom$C$OWNROOM[idx],
      classroom$C$PRIOR_ACQ[idx]
    )
    W <- cbind(1, C_embed)
    observed_rows[[k]] <- data.frame(
      class_id = names(classrooms)[k],
      as.list(network_stats(D)),
      stringsAsFactors = FALSE
    )

    for (bb in seq_along(draw_ids)) {
      ee <- local_ids[bb]
      embedding_result <- fits[[chain_ids[bb]]]
      b_pi <- embedding_result$b_pi
      U <- embedding_result$U[[k]][ee, , ]
      B <- U %*% t(U)
      beta <- as.numeric(embedding_result$beta[ee, seq_len(ncol(C_embed))])
      gamma <- as.numeric(embedding_result$gamma[ee, ])
      mean_m <- embedding_result$alpha[ee, k] + B[idx] +
        embedding_result$delta[ee, k] * A[idx] + as.numeric(C_embed %*% beta)
      sd_m <- 1 / sqrt(embedding_result$phi[ee])
      zi_logit <- as.numeric(W %*% gamma)
      if (!is.null(b_pi)) zi_logit <- zi_logit + b_pi[ee, k]
      pi_zero <- inv_logit(zi_logit)

      sim_vals <- integer(nrow(idx))
      for (rr in seq_len(nrow(idx))) {
        if (rbinom(1, 1, pi_zero[rr]) == 1L) {
          sim_vals[rr] <- 0L
        } else {
          probs <- diff(pnorm(cutpoints, mean = mean_m[rr], sd = sd_m))
          probs <- pmax(probs, 0)
          probs <- probs / sum(probs)
          sim_vals[rr] <- sample(category_values, size = 1L, prob = probs)
        }
      }

      sim_D <- matrix(0L, n, n)
      sim_D[idx] <- sim_vals
      sim_D[cbind(idx[, 2], idx[, 1])] <- sim_vals
      replicate_rows[[length(replicate_rows) + 1L]] <- data.frame(
        class_id = names(classrooms)[k],
        draw_id = draw_ids[bb],
        as.list(network_stats(sim_D)),
        stringsAsFactors = FALSE
      )
    }
  }

  observed_stats <- do.call(rbind, observed_rows)
  replicated_stats <- do.call(rbind, replicate_rows)
  stat_names <- setdiff(names(observed_stats), "class_id")

  summary_rows <- list()
  for (k in unique(observed_stats$class_id)) {
    obs <- observed_stats[observed_stats$class_id == k, , drop = FALSE]
    repk <- replicated_stats[replicated_stats$class_id == k, , drop = FALSE]
    for (nm in stat_names) {
      vals <- repk[[nm]]
      ci <- quantile(vals, c(0.025, 0.975), na.rm = TRUE)
      summary_rows[[length(summary_rows) + 1L]] <- data.frame(
        class_id = k,
        statistic = nm,
        observed = obs[[nm]],
        posterior_mean = mean(vals, na.rm = TRUE),
        lower_95 = ci[1],
        upper_95 = ci[2],
        outside_95 = obs[[nm]] < ci[1] || obs[[nm]] > ci[2],
        stringsAsFactors = FALSE
      )
    }
  }
  ppc_summary <- do.call(rbind, summary_rows)
  ppc_summary
}

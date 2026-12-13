#!/usr/bin/env Rscript

source(file.path("R", "settings.R"))
source(file.path("R", "recens_data.R"))
source(file.path("R", "fit.R"))

args <- commandArgs(trailingOnly = TRUE)
stage <- if (length(args)) args[1L] else "all"
variants <- c("primary", "swapped", "common")
out <- file.path("results", "recens")
input_path <- file.path(out, "input.rds")

fit_path <- function(variant, chain) {
  file.path(out, variant, sprintf("chain_%02d.rds", chain))
}

prepare <- function() {
  classrooms <- read_recens()
  write_recens_descriptives(classrooms, out)
  save_result(classrooms, input_path)
}

variant_data <- function(variant) {
  classrooms <- normalize_classrooms(readRDS(input_path))
  if (variant == "swapped") swap_friendship_order(classrooms) else classrooms
}

fit_chain <- function(variant, chain) {
  path <- fit_path(variant, chain)
  if (file.exists(path)) {
    message("Saved chain: ", path)
    return(invisible(path))
  }
  fitted <- fit_joint_model(variant_data(variant), "recens", 2026081900L + chain,
                            sigma_pi_prior_scale = as.numeric(variant != "common"))
  save_result(fitted, path)
  invisible(path)
}

summarize <- function() {
  source(file.path("R", "recens_effects.R"), local = TRUE)
  source(file.path("R", "network_ppc.R"), local = TRUE)
  source(file.path("R", "recens_diagnostics.R"), local = TRUE)
  needed <- unlist(lapply(variants, fit_path, chain = 1:4))
  if (!all(file.exists(needed))) stop("Run all four chains of each RECENS fit first.")

  network <- list()
  for (variant in variants) {
    classrooms <- variant_data(variant)
    fits <- unname(lapply(lapply(fit_path(variant, 1:4), read_fit), `[[`, "result"))
    if (variant != "swapped") {
      network[[variant]] <- network_ppc(classrooms, fits)
      write_table(network[[variant]], file.path(out, variant, "network_ppc.csv"))
    }
    if (variant == "common") next

    gcomp <- recens_gcomp(classrooms, fits, if (variant == "primary") rho_grid else 0)
    destination <- file.path(out, variant)
    save_result(gcomp, file.path(destination, "effects.rds"))
    write_table(gcomp$baseline, file.path(destination, "effects.csv"))
    write_table(gcomp$sensitivity_summary, file.path(destination, "equal_class_rho.csv"))
    write_recens_fit_summary(fits, gcomp, destination)
    if (variant == "primary") recens_diagnostics(classrooms, fits, gcomp, destination)
  }

  primary <- network$primary
  primary$class <- match(primary$class_id, names(readRDS(input_path)))
  write_table(primary, file.path(out, "network_ppc.csv"))
  none <- do.call(rbind, lapply(c("primary", "common"), function(variant) {
    data <- subset(network[[variant]], statistic == "prop_0")
    data.frame(class = sprintf("Class %02d", seq_len(nrow(data))),
      model = if (variant == "primary") "Classroom-specific intercept" else "Common intercept",
      observed = data$observed, predicted_mean = data$posterior_mean,
      predictive_lower = data$lower_95, predictive_upper = data$upper_95,
      observed_in_interval = !data$outside_95)
  }))
  write_table(none, file.path(out, "none_ppc_comparison.csv"))
}

write_recens_fit_summary <- function(fits, gcomp, out) {
  K <- ncol(fits[[1L]]$delta)
  groups <- c("Upper", sprintf("Class %02d", seq_len(K)), "Equal-class")
  hpdi <- function(x) c(mean = mean(x), setNames(as.numeric(HDInterval::hdi(x)), c("lower", "upper")))
  paths <- lapply(c("delta", "theta_m"), function(quantity) {
    draws <- do.call(rbind, lapply(fits, function(x) {
      if (quantity == "delta") cbind(x$mu_delta, x$delta, rowMeans(x$delta)) else
        cbind(x$theta[, 3L], x$theta_k[, , 3L], rowMeans(x$theta_k[, , 3L]))
    }))
    data.frame(group = groups, quantity = quantity, t(apply(draws, 2L, hpdi)))
  })
  effects <- subset(gcomp$baseline, quantity %in% c("NDE0", "NIE1", "TE"))
  effects <- setNames(effects[c("group", "quantity", "mean_integrated", "lower_integrated",
                                "upper_integrated")], c("group", "quantity", "mean", "lower", "upper"))
  write_table(do.call(rbind, c(paths, list(effects))), file.path(out, "figure_stats.csv"))

  core <- lapply(fits, function(x) {
    cbind(mu_alpha = x$mu_alpha, tau_alpha2 = x$tau_alpha2, mu_delta = x$mu_delta,
          tau_delta2 = x$tau_delta2, phi = x$phi,
          setNames(as.data.frame(x$alpha), paste0("alpha_", seq_len(K))),
          setNames(as.data.frame(x$delta), paste0("delta_", seq_len(K))),
          setNames(as.data.frame(x$beta), paste0("beta_", 1:4)),
          setNames(as.data.frame(x$gamma), paste0("gamma_", 1:5)),
          setNames(as.data.frame(x$theta), paste0("theta_upper_", 1:7)),
          sigma_pi = x$sigma_pi,
          setNames(as.data.frame(x$b_pi), paste0("b_pi_", seq_len(K))))
  })
  columns <- names(core[[1L]])
  draws <- array(NA_real_, c(nrow(core[[1L]]), length(fits), length(columns)),
                 dimnames = list(NULL, NULL, columns))
  for (chain in seq_along(fits)) draws[, chain, ] <- as.matrix(core[[chain]])
  write_table(posterior::summarise_draws(posterior::as_draws_array(draws)),
              file.path(out, "convergence.csv"))
}

if (stage == "all" && length(args) <= 1L) {
  if (!file.exists(input_path)) prepare()
  for (variant in variants) for (chain in 1:4) fit_chain(variant, chain)
  summarize()
} else if (stage == "prepare" && length(args) == 1L) {
  if (!file.exists(input_path)) prepare()
} else if (stage == "fit" && length(args) == 3L) {
  variant <- match.arg(args[2L], variants)
  chain <- suppressWarnings(as.integer(args[3L]))
  if (!chain %in% 1:4) stop("CHAIN must be an integer from 1 through 4.")
  fit_chain(variant, chain)
} else if (stage == "summarize" && length(args) == 1L) {
  summarize()
} else {
  stop("Usage: recens.R [all | prepare | fit VARIANT CHAIN | summarize]")
}

#!/usr/bin/env Rscript

rm(list = ls())

MODEL_KIND <- "latent_mstar"
MODEL_SEED_OFFSET <- 0L

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L || length(args) > 5L) {
  stop("Usage: generate_simulation.R REP OUTPUT ZI_TARGET PROFILE [synthetic]")
}
replication <- as.integer(args[1L])
output_file <- args[2L]
synthetic <- length(args) == 5L
if (synthetic && args[5L] != "synthetic") stop("Unknown generation mode.")
zi_requested <- length(args) >= 3L
zi_target <- if (zi_requested) as.numeric(args[3]) else 0
category_code <- if (length(args) >= 4L) args[4] else "balanced"
profile_table <- read.csv(file.path("config", "simulation_profiles.csv"))
category_profiles <- setNames(
  lapply(seq_len(nrow(profile_table)), function(i) {
    as.numeric(profile_table[i, c("lost", "none", "new", "kept")])
  }),
  profile_table$profile
)
if (!is.finite(replication) || replication < 1L) stop("replication must be positive")
if (!is.finite(zi_target) || zi_target < 0 || zi_target > 0.90) {
  stop("zi_target must be between 0 and 0.90")
}
if (!category_code %in% names(category_profiles)) {
  stop("Unknown category profile: ", category_code)
}
category_target <- category_profiles[[category_code]]
zi_code <- sprintf("zi%03d", as.integer(round(100 * zi_target)))
seed <- 2026081800L + MODEL_SEED_OFFSET + replication
set.seed(seed)

inv_logit <- function(x) 1 / (1 + exp(-x))
rmvn1 <- function(mu, Sigma) as.numeric(mu + drop(t(chol(Sigma)) %*% rnorm(length(mu))))
riwish1 <- function(nu, S) solve(rWishart(1L, nu, solve(S))[, , 1L])
rinvgamma1 <- function(shape, scale) 1 / rgamma(1L, shape = shape, rate = scale)
make_compound_cov <- function(sds, rho = 0.10) {
  R <- matrix(rho, length(sds), length(sds)); diag(R) <- 1
  diag(sds) %*% R %*% diag(sds)
}
sym_from_upper <- function(n, idx, values, diag_value = 0) {
  out <- matrix(0, n, n); out[idx] <- values; out <- out + t(out); diag(out) <- diag_value; out
}
category_prob <- function(eta, sd_eps, cuts) {
  cbind(
    pnorm(cuts[1], eta, sd_eps),
    pnorm(cuts[2], eta, sd_eps) - pnorm(cuts[1], eta, sd_eps),
    pnorm(cuts[3], eta, sd_eps) - pnorm(cuts[2], eta, sd_eps),
    1 - pnorm(cuts[3], eta, sd_eps)
  )
}
observed_category_prob <- function(ordinal_prob, pi_zero) {
  keep <- 1 - pi_zero
  cbind(
    keep * ordinal_prob[, 1],
    pi_zero + keep * ordinal_prob[, 2],
    keep * ordinal_prob[, 3],
    keep * ordinal_prob[, 4]
  )
}
to_category <- function(z, cuts) {
  out <- rep.int(2L, length(z)); out[z <= cuts[3]] <- 1L
  out[z <= cuts[2]] <- 0L; out[z <= cuts[1]] <- -1L; out
}

K <- if (synthetic) 3L else 20L
node_size_support <- if (synthetic) c(7L, 8L, 9L) else c(20L, 25L, 30L)
node_size_prob <- rep(1 / 3, 3L)
class_sizes <- sample(node_size_support, K, replace = TRUE, prob = node_size_prob)
p_treated <- 0.15
d <- 2L
p_embed <- 4L
cuts <- qnorm(c(0.25, 0.50, 0.75))
category_labels <- c(-1L, 0L, 1L, 2L)

# Calibration constants are shared across replications.
m_alpha_center <- -0.1914006
m_delta_center <- 0.60
beta_center <- c(0.12, -0.10, 0.08, 0.10)
beta_hyper_sd <- 0.04
phi_center <- 1.1057669

# For IG(shape, scale), the mean is scale / (shape - 1).
alpha_ig_shape <- 8
alpha_ig_scale <- (alpha_ig_shape - 1) * 0.25^2
delta_ig_shape <- 8
delta_ig_scale <- (delta_ig_shape - 1) * 0.15^2
alpha_kappa <- 16
delta_kappa <- 16
phi_shape <- 25
phi_rate <- phi_shape / phi_center

tau_alpha2_true <- rinvgamma1(alpha_ig_shape, alpha_ig_scale)
tau_delta2_true <- rinvgamma1(delta_ig_shape, delta_ig_scale)
mu_alpha_true <- rnorm(1L, m_alpha_center, sqrt(tau_alpha2_true / alpha_kappa))
mu_delta_true <- rnorm(1L, m_delta_center, sqrt(tau_delta2_true / delta_kappa))
beta_true <- rnorm(p_embed, beta_center, beta_hyper_sd)
phi_true <- rgamma(1L, shape = phi_shape, rate = phi_rate)
sd_eps <- 1 / sqrt(phi_true)

alpha_true <- rnorm(K, mu_alpha_true, sqrt(tau_alpha2_true))
delta_true <- rnorm(K, mu_delta_true, sqrt(tau_delta2_true))

base <- vector("list", K)
for (k in seq_len(K)) {
  n <- class_sizes[k]
  idx <- which(upper.tri(matrix(0, n, n), diag = FALSE), arr.ind = TRUE)
  A_vec <- rbinom(nrow(idx), 1L, p_treated)
  A <- sym_from_upper(n, idx, A_vec, diag_value = 0)

  node_attr <- cbind(
    rbinom(n, 1, 0.50), rbinom(n, 1, 0.35),
    rbinom(n, 1, 0.55), rbinom(n, 1, 0.30)
  )
  C_mats <- lapply(seq_len(p_embed), function(j) {
    out <- outer(node_attr[, j], node_attr[, j], function(x, y) as.numeric(x == y))
    diag(out) <- 0; out
  })
  C_upper <- do.call(cbind, lapply(C_mats, function(x) x[idx]))
  U <- matrix(rnorm(n * d, sd = 0.28), n, d)
  gram <- rowSums(U[idx[, 1], , drop = FALSE] * U[idx[, 2], , drop = FALSE])
  eta0 <- alpha_true[k] + gram + as.numeric(C_upper %*% beta_true)
  eta1 <- eta0 + delta_true[k]
  eta_obs <- eta0 + delta_true[k] * A_vec
  M_obs <- eta_obs + rnorm(nrow(idx), sd = sd_eps)
  D_vec <- to_category(M_obs, cuts)
  base[[k]] <- list(
    n = n, idx = idx, A = A, A_vec = A_vec, C_mats = C_mats,
    C_upper = C_upper, U = U, gram = gram, eta0 = eta0, eta1 = eta1,
    M_obs = M_obs, D_ordinal = D_vec, D_vec = D_vec
  )
}

# Concentrated profiles use empirical thresholds in the generating model.
if (category_code != "balanced") {
  latent_responses <- unlist(lapply(base, `[[`, "M_obs"), use.names = FALSE)
  cuts <- as.numeric(quantile(latent_responses, probs = cumsum(category_target)[1:3],
                              names = FALSE, type = 8))
  for (k in seq_len(K)) {
    base[[k]]$D_ordinal <- to_category(base[[k]]$M_obs, cuts)
    base[[k]]$D_vec <- base[[k]]$D_ordinal
  }
}

theta_names <- c("Intercept_Y", "A_Y", "M_Y", paste0("C_Y_", seq_len(4L)))
theta_center <- c(-1.00, 0.25, 0.45, 0.12, -0.08, 0.08, 0.05)
theta_target_Sigma <- make_compound_cov(c(0.25, 0.16, 0.16, 0.10, 0.10, 0.10, 0.10), 0.10)
p_theta <- length(theta_center)
theta_iw_nu <- p_theta + 10L
theta_iw_S <- (theta_iw_nu - p_theta - 1L) * theta_target_Sigma
theta_kappa <- 16
Sigma_theta <- riwish1(theta_iw_nu, theta_iw_S)
theta_upper <- rmvn1(theta_center, Sigma_theta / theta_kappa)
theta_k <- t(vapply(seq_len(K), function(k) rmvn1(theta_upper, Sigma_theta), numeric(p_theta)))
colnames(theta_k) <- theta_names

# The paired design reuses slopes and uniforms across zero-inflation targets.
zi_slope_sd <- 0.15
zi_seed <- 2026091800L + MODEL_SEED_OFFSET + replication
W_all <- do.call(rbind, lapply(base, function(x) cbind(1, x$C_upper)))
if (!zi_requested) {
  gamma_slopes_true <- rep(0, p_embed)
  gamma_intercept_true <- -Inf
  pi_all <- rep(0, nrow(W_all))
} else {
  set.seed(zi_seed)
  gamma_slopes_true <- rnorm(p_embed, 0, zi_slope_sd)
  linear_without_intercept <- as.numeric(W_all[, -1, drop = FALSE] %*% gamma_slopes_true)
  if (zi_target == 0) {
    gamma_intercept_true <- -Inf
    pi_all <- rep(0, nrow(W_all))
  } else {
    gamma_intercept_true <- uniroot(
      function(b0) mean(inv_logit(b0 + linear_without_intercept)) - zi_target,
      interval = c(-30, 30), tol = 1e-12
    )$root
    pi_all <- inv_logit(gamma_intercept_true + linear_without_intercept)
  }
}
gamma_true <- c(gamma_intercept_true, gamma_slopes_true)
structural_all <- if (zi_requested) {
  as.integer(runif(length(pi_all)) < pi_all)
} else {
  integer(length(pi_all))
}
offset <- 0L
for (k in seq_len(K)) {
  nk <- length(base[[k]]$D_ordinal)
  take <- offset + seq_len(nk)
  base[[k]]$pi_zero <- pi_all[take]
  base[[k]]$structural_zero <- structural_all[take]
  base[[k]]$D_vec <- ifelse(structural_all[take] == 1L, 0L, base[[k]]$D_ordinal)
  offset <- offset + nk
}

classrooms <- vector("list", K)
names(classrooms) <- sprintf("classroom_%02d", seq_len(K))
eta0_list <- eta1_list <- g0_list <- g1_list <- C_list <- vector("list", K)
M_observed <- Gram_true <- vector("list", K)

for (k in seq_len(K)) {
  x <- base[[k]]; idx <- x$idx; n <- x$n
  y_eta <- theta_k[k, 1] + theta_k[k, 2] * x$A_vec +
    theta_k[k, 3] * x$M_obs + as.numeric(x$C_upper %*% theta_k[k, 4:7])
  Y_vec <- rbinom(length(y_eta), 1L, inv_logit(y_eta))
  classrooms[[k]] <- list(
    class_id = k,
    D = sym_from_upper(n, idx, x$D_vec, diag_value = 0),
    A_all = x$A, A_sim = x$A,
    Y_sim = sym_from_upper(n, idx, Y_vec, diag_value = NA_real_),
    C = list(
      GENC = x$C_mats[[1]], ETHNIC = x$C_mats[[2]],
      OWNROOM = x$C_mats[[3]], PRIOR_ACQ = x$C_mats[[4]]
    )
  )
  eta0_list[[k]] <- x$eta0; eta1_list[[k]] <- x$eta1
  g0_list[[k]] <- observed_category_prob(category_prob(x$eta0, sd_eps, cuts), x$pi_zero)
  g1_list[[k]] <- observed_category_prob(category_prob(x$eta1, sd_eps, cuts), x$pi_zero)
  C_list[[k]] <- x$C_upper
  M_observed[[k]] <- sym_from_upper(n, idx, x$M_obs, diag_value = NA_real_)
  Gram_true[[k]] <- x$U %*% t(x$U)
}

# Reference risks use the midpoints of 200 normal probability bins.
latent_effect <- function(theta, C, eta0, eta1, sd_eps, n_quad = 200L) {
  eps <- qnorm((seq_len(n_quad) - 0.5) / n_quad) * sd_eps
  eta_C <- as.numeric(C %*% theta[4:7])
  integrate_mean <- function(a, mmean) mean(vapply(eps, function(e) {
    mean(inv_logit(theta[1] + theta[2] * a + theta[3] * (mmean + e) + eta_C))
  }, numeric(1)))
  r00 <- integrate_mean(0, eta0); r10 <- integrate_mean(1, eta0)
  r01 <- integrate_mean(0, eta1); r11 <- integrate_mean(1, eta1)
  c(
    NDE0 = r10-r00, NDE1 = r11-r01, NIE0 = r01-r00, NIE1 = r11-r10,
    TE = r11-r00, ANDE = ((r10-r00)+(r11-r01))/2,
    ANIE = ((r01-r00)+(r11-r10))/2, M_to_Y = unname(theta[3])
  )
}
effect_class <- t(vapply(seq_len(K), function(k) {
  latent_effect(theta_k[k, ], C_list[[k]], eta0_list[[k]], eta1_list[[k]], sd_eps)
}, numeric(8L)))
effect_upper <- latent_effect(
  theta_upper, do.call(rbind, C_list), unlist(eta0_list, use.names = FALSE),
  unlist(lapply(eta0_list, function(x) x + mu_delta_true), use.names = FALSE), sd_eps
)

all_D <- unlist(lapply(classrooms, function(s) s$D[upper.tri(s$D)]))
all_A <- unlist(lapply(classrooms, function(s) s$A_sim[upper.tri(s$A_sim)]))
all_Y <- unlist(lapply(classrooms, function(s) s$Y_sim[upper.tri(s$Y_sim)]))
expected_category <- colMeans(do.call(rbind, lapply(seq_len(K), function(k) {
  observed_category_prob(
    category_prob(base[[k]]$eta0 + delta_true[k] * base[[k]]$A_vec, sd_eps, cuts),
    base[[k]]$pi_zero
  )
})))
ordinal_expected_category <- colMeans(do.call(rbind, lapply(seq_len(K), function(k) {
  category_prob(base[[k]]$eta0 + delta_true[k] * base[[k]]$A_vec, sd_eps, cuts)
})))
all_D_ordinal <- unlist(lapply(base, `[[`, "D_ordinal"), use.names = FALSE)
ordinal_realized_category <- as.numeric(prop.table(table(factor(all_D_ordinal, levels = category_labels))))
realized_category <- as.numeric(prop.table(table(factor(all_D, levels = category_labels))))
realized_structural_zero <- mean(structural_all)

generative_hyperprior <- list(
  node_size_support = node_size_support, node_size_probability = node_size_prob,
  treatment_probability = p_treated,
  alpha = list(center = m_alpha_center, variance_shape = alpha_ig_shape,
               variance_scale = alpha_ig_scale, mean_kappa = alpha_kappa),
  delta = list(center = m_delta_center, variance_shape = delta_ig_shape,
               variance_scale = delta_ig_scale, mean_kappa = delta_kappa),
  beta = list(center = beta_center, sd = beta_hyper_sd),
  gamma = list(slope_sd = zi_slope_sd, target_mean_probability = zi_target),
  phi = list(shape = phi_shape, rate = phi_rate),
  theta = list(center = theta_center, iw_nu = theta_iw_nu,
               iw_S = theta_iw_S, mean_kappa = theta_kappa)
)
truth <- list(
  model = MODEL_KIND, structural_zero_probability = zi_target,
  expected_structural_zero_probability = mean(pi_all),
  realized_structural_zero_probability = realized_structural_zero,
  structural_zero_target = zi_target, zi_code = zi_code,
  category_code = category_code, category_target = category_target,
  cutpoints = cuts,
  category_labels = category_labels,
  expected_category_proportion = setNames(expected_category, category_labels),
  realized_category_proportion = setNames(realized_category, category_labels),
  ordinal_expected_category_proportion = setNames(ordinal_expected_category, category_labels),
  ordinal_realized_category_proportion = setNames(ordinal_realized_category, category_labels),
  calibration = list(
    method = if (category_code == "balanced") "fixed population-center calibration" else
      "paired empirical-quantile category calibration",
    m_alpha_center = m_alpha_center
  ),
  generative_hyperprior = generative_hyperprior,
  embedding = list(
    mu_alpha = mu_alpha_true, tau_alpha2 = tau_alpha2_true, alpha = alpha_true,
    mu_delta = mu_delta_true, tau_delta2 = tau_delta2_true, delta = delta_true,
    beta = beta_true, gamma = gamma_true, phi = phi_true,
    pi_zero = lapply(base, `[[`, "pi_zero"),
    structural_zero = lapply(base, `[[`, "structural_zero"),
    U = lapply(base, `[[`, "U"), Gram = Gram_true,
    eta0 = eta0_list, eta1 = eta1_list, g0 = g0_list, g1 = g1_list,
    M_observed = M_observed
  ),
  outcome = list(theta_names = theta_names, theta = theta_upper,
                 theta_k = theta_k, Sigma_theta = Sigma_theta),
  effects = list(upper = effect_upper, class = effect_class)
)
sim_metadata <- list(
  design = if (zi_requested) "production_plausible_hyperprior_zi_sensitivity_v1" else "production_plausible_hyperprior_v1",
  replication = replication, seed = seed, zi_seed = zi_seed, zi_code = zi_code,
  category_code = category_code, category_target = category_target,
  structural_zero_target = zi_target,
  expected_structural_zero_probability = mean(pi_all),
  realized_structural_zero_probability = realized_structural_zero,
  K = K, class_sizes = class_sizes, total_dyads = length(all_A),
  treated_dyads = sum(all_A), realized_treatment_probability = mean(all_A),
  no_structural_zero = zi_target == 0, ordinal_category_target = category_target,
  outcome_events = sum(all_Y), outcome_prevalence = mean(all_Y),
  outcome_dgp = "Y depends on the realized mediator M"
)

if (file.exists(output_file)) stop("Refusing to overwrite generated data: ", output_file)
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
save(classrooms, truth, sim_metadata, file = output_file)
cat("Saved:", output_file, "\n")
cat("Model:", MODEL_KIND, "| design:", sim_metadata$design, "\n")
cat("Category profile:", category_code, "| target:",
    paste(sprintf("%.2f", category_target), collapse = ", "), "\n")
cat("Class sizes:", paste(class_sizes, collapse = ","), "\n")
cat("Dyads:", length(all_A), "| treated:", sum(all_A), sprintf("(%.3f)\n", mean(all_A)))
cat("Expected D proportions:", paste(sprintf("%.3f", expected_category), collapse = ", "), "\n")
cat("Realized D proportions:", paste(sprintf("%.3f", realized_category), collapse = ", "), "\n")
cat("ZI target/expected/realized:", sprintf("%.3f / %.3f / %.3f\n", zi_target, mean(pi_all), realized_structural_zero))
cat("Outcome events:", sum(all_Y), "/", length(all_Y), sprintf("(%.3f)\n", mean(all_Y)))

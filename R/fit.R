############################################################
# Joint MCMC fitting
############################################################

fit_joint_model <- function(classrooms, application, seed, niter = 100000L,
                            nburn = 50000L, nthin = 20L, nprint = 10000L,
                            sigma_pi_prior_scale = 1) {
  application <- match.arg(application, c("recens", "simulation"))
  classroom_intercepts <- application == "recens" && sigma_pi_prior_scale > 0
  cpp_path <- file.path("src", if (classroom_intercepts) "recens_sampler.cpp" else
    "simulation_sampler.cpp")
  sampler <- new.env()
  # Armadillo draws from R's RNG.
  suppressPackageStartupMessages({
    library(Rcpp)
    library(RcppArmadillo)
  })
  set.seed(seed)
  Rcpp::sourceCpp(cpp_path, env = sampler)
  Y_name <- if (application == "recens") "Y_drink" else "Y_sim"
  A_name <- if (application == "recens") "A_drink" else "A_sim"
  D_by_class <- vector("list", length(classrooms))
  C_by_class <- vector("list", length(classrooms))
  data_A <- vector("list", length(classrooms))
  data_W <- vector("list", length(classrooms))
  outcome_Y <- vector("list", length(classrooms))
  outcome_A <- vector("list", length(classrooms))
  outcome_C <- vector("list", length(classrooms))
  U0 <- vector("list", length(classrooms))

  p <- 4L
  q <- 5L
  d <- 2L
  embedding_covariates <- c("GENC", "ETHNIC", "OWNROOM", "PRIOR_ACQ")
  outcome_covariates <- embedding_covariates
  c_y <- length(outcome_covariates)

  for (g in seq_along(classrooms)) {
    classroom <- classrooms[[g]]
    D_k <- classroom$D
    if (is.null(D_k)) stop("D missing in classroom ", g)
    n <- nrow(D_k)

    A_delta <- classroom$A_all
    if (is.null(A_delta)) stop("A_all missing in classroom ", g)
    A_delta[is.na(A_delta)] <- 0
    diag(A_delta) <- 0

    D_by_class[[g]] <- D_k
    data_A[[g]] <- A_delta

    C_cube <- array(0, dim = c(n, n, p))
    C_cube[, , 1] <- classroom$C$GENC
    C_cube[, , 2] <- classroom$C$ETHNIC
    C_cube[, , 3] <- classroom$C$OWNROOM
    C_cube[, , 4] <- classroom$C$PRIOR_ACQ
    C_by_class[[g]] <- C_cube

    Wcube <- array(0, dim = c(n, n, q))
    Wcube[, , 1] <- 1
    Wcube[, , 2] <- classroom$C$GENC
    Wcube[, , 3] <- classroom$C$ETHNIC
    Wcube[, , 4] <- classroom$C$OWNROOM
    Wcube[, , 5] <- classroom$C$PRIOR_ACQ
    data_W[[g]] <- Wcube

    Y_out <- classroom[[Y_name]]
    A_out <- classroom[[A_name]]
    if (is.null(Y_out) || is.null(A_out)) {
      stop("Missing ", Y_name, " or ", A_name, " in classroom ", g)
    }
    outcome_Y[[g]] <- Y_out
    outcome_A[[g]] <- A_out

    Ccube_out <- array(0, dim = c(n, n, c_y))
    Ccube_out[, , 1] <- classroom$C$GENC
    Ccube_out[, , 2] <- classroom$C$ETHNIC
    Ccube_out[, , 3] <- classroom$C$OWNROOM
    Ccube_out[, , 4] <- classroom$C$PRIOR_ACQ
    outcome_C[[g]] <- Ccube_out

    U0[[g]] <- matrix(rnorm(n * d), n, d)
  }

  nu0 <- d + 2
  sigma_u2 <- 1
  S0 <- (nu0 - d - 1) * sigma_u2 * diag(d)

  sampler_args <- list(
    D = D_by_class,
    C = C_by_class,
    A_delta = data_A,
    U = U0,
    nrank = d,
    S0 = S0,
    nu0 = nu0,
    mk_pr_mean = rep(0, d),
    kappa0 = 0.01,
    phi = 1.0,
    a_phi = 2.0,
    b_phi = 2.0,
    tau_pr_a = 0.01,
    tau_pr_b = 0.01,
    tau0 = 10,
    niter = niter,
    nburn = nburn,
    nthin = nthin,
    nprint = nprint,
    beta_pr_mean = rep(0, p),
    beta_pr_cov = diag(100, p),
    delta_tau0 = 10,
    delta_pr_a = 0.01,
    delta_pr_b = 0.01,
    W = data_W,
    gamma_pr_mean = rep(0, q),
    gamma_pr_cov = diag(100, q),
    gamma_mh_sd = 0.05,
    outcome_Y = outcome_Y,
    outcome_A = outcome_A,
    outcome_C = outcome_C,
    theta_pr_mean = rep(0, 3L + c_y),
    theta_kappa0 = 0.01,
    theta_S0 = diag(3L + c_y),
    theta_nu0 = 3L + c_y + 2L,
    cutpoints_input = qnorm(c(0.25, 0.50, 0.75)),
    save_raw_u = FALSE
  )

  if (classroom_intercepts) sampler_args$sigma_pi_prior_scale <- sigma_pi_prior_scale
  result <- do.call(sampler$HNetMedIntegrated, sampler_args)
  stopifnot(all(is.finite(result$phi)), all(result$phi > 0),
            max(abs(sweep(result$cutpoints, 2L, sampler_args$cutpoints_input, "-"))) < 1e-12)
  list(result = result, hyper = list(seed = seed, niter = niter, nburn = nburn,
       nthin = nthin, Y_name = Y_name, A_name = A_name, d = d,
       embedding_covariates = embedding_covariates, outcome_covariates = outcome_covariates,
       cutpoint_policy = "fixed_standard_normal_quartiles", truth_used_for_fitting = FALSE,
       sigma_pi_prior_scale = if (application == "recens") sigma_pi_prior_scale else 0))
}

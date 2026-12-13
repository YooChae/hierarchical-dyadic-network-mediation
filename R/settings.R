covariates <- c("GENC", "ETHNIC", "OWNROOM", "PRIOR_ACQ")
rho_grid <- seq(-0.9, 0.9, by = 0.1)
profiles <- c("balanced", "minus1_heavy", "zero_heavy", "plus1_heavy", "plus2_heavy")

write_table <- function(data, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(data, path, row.names = FALSE)
}

save_result <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) stop("Could not save ", path)
}

# Rename saved fields in memory when opening older analysis files.
rename_saved_fields <- function(object, field_map) {
  legacy <- match(names(object), names(field_map))
  fields <- which(!is.na(legacy))
  if (!length(fields)) return(object)
  replacement <- unname(field_map[legacy[fields]])
  if (any(replacement %in% names(object))) stop("Saved object has both old and new field names.")
  names(object)[fields] <- replacement
  object
}

normalize_classrooms <- function(classrooms) {
  classrooms[] <- lapply(classrooms, rename_saved_fields, field_map = c(friend_change = "D"))
  classrooms
}

load_dataset <- function(path) {
  dataset <- new.env(parent = emptyenv())
  load(path, envir = dataset)
  if (is.null(dataset$classrooms)) dataset$classrooms <- dataset$sim_schools
  dataset$classrooms <- normalize_classrooms(dataset$classrooms)
  dataset
}

read_fit <- function(path) {
  fitted <- if (tolower(tools::file_ext(path)) %in% c("rdata", "rda")) {
    saved <- new.env(parent = emptyenv())
    load(path, envir = saved)
    list(result = saved$result, hyper = saved$hyper)
  } else {
    readRDS(path)
  }
  fitted$result <- rename_saved_fields(fitted$result, c(
    zq = "cutpoints", zi_class_offset = "b_pi", zi_class_sd = "sigma_pi",
    theta_Sigma = "Sigma_theta", u_mu = "m_k", u_cov = "Sigma_k",
    tau_alpha = "tau_alpha2", tau_delta = "tau_delta2",
    zi_class_offset_accept_rate = "z_k_accept_rate",
    zi_class_sd_accept_rate = "log_sigma_pi_accept_rate"
  ))
  fitted$hyper <- rename_saved_fields(fitted$hyper,
                                     c(zi_class_sd_halfnormal_scale = "sigma_pi_prior_scale"))
  fitted
}

generate_dataset <- function(row, path, synthetic = FALSE) {
  if (file.exists(path)) return(invisible(path))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  args <- c("analysis/generate_simulation.R", row$replication, temporary,
            row$zi_percent / 100, row$profile, if (synthetic) "synthetic")
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c("--vanilla", vapply(args, shQuote, character(1L))))
  if (status != 0L || !file.rename(temporary, path)) stop("Simulation generation failed.")
  invisible(path)
}

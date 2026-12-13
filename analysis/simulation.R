#!/usr/bin/env Rscript

source(file.path("R", "settings.R"))
source(file.path("R", "fit.R"))

design <- read.csv(file.path("config", "simulation_design.csv"))
out <- file.path("results", "simulation")
stopifnot(nrow(design) == 3000L, identical(design$case_id, seq_len(3000L)),
          all(table(design$profile, design$zi_percent, design$replication) == 1L))

case_path <- function(id) file.path(out, "cases", sprintf("%04d", id))
result_path <- function(id) file.path(case_path(id), "evaluation.rds")

run_case <- function(id) {
  if (file.exists(result_path(id))) {
    message("Saved case: ", id)
    return(invisible(NULL))
  }
  row <- design[id, ]
  path <- case_path(id)
  data_path <- file.path(path, "input.RData")
  generate_dataset(row, data_path)
  observed <- load_dataset(data_path)

  seed_base <- if (row$profile == "balanced") 2026100000L else 2027100000L
  seed <- seed_base + row$zi_percent * 1000L + row$replication * 10L + 1L
  fit_path <- file.path(path, "fit.rds")
  fitted <- if (file.exists(fit_path)) read_fit(fit_path) else {
    fit <- fit_joint_model(observed$classrooms, "simulation", seed)
    save_result(fit, fit_path)
    fit
  }
  evaluated <- evaluate_simulation(row, observed, fitted)
  # Single-chain ESS for the additional-zero regression.
  evaluated$audit$gamma_min_ess <- min(coda::effectiveSize(fitted$result$gamma))
  save_result(evaluated, result_path(id))
  message("Completed simulation case ", id)
}

summarize_simulation <- function() {
  source(file.path("R", "simulation_summary.R"), local = TRUE)
  paths <- result_path(design$case_id)
  if (!all(file.exists(paths))) stop(sum(!file.exists(paths)), " simulation cases are missing.")
  cases <- lapply(paths, readRDS)
  bind <- function(name) do.call(rbind, lapply(cases, `[[`, name))
  class_effects <- bind("baseline")
  curves <- bind("sensitivity")
  audit <- bind("audit")
  stopifnot(nrow(class_effects) == 300000L, nrow(curves) == 285000L,
            all(audit$draws == 2500L), all(audit$classrooms == 20L), all(audit$rho_levels == 19L),
            !anyDuplicated(class_effects[c("case_id", "class_index", "effect")]),
            !anyDuplicated(curves[c("case_id", "rho", "effect")]))
  names(class_effects)[names(class_effects) == "probability_positive"] <- "posterior_probability_positive"
  class_effects$zi_code <- sprintf("zi%03d", round(100 * class_effects$zi_target))
  metrics <- do.call(rbind, lapply(profiles, function(p) {
    summarize_profile(class_effects[class_effects$profile == p, ], p)
  }))
  write_table(metrics, file.path(out, "metrics.csv"))
  for (file in c("class_effects", "rho_curves")) {
    data <- if (file == "class_effects") class_effects else curves
    connection <- gzfile(file.path(out, paste0(file, ".csv.gz")), "wt")
    tryCatch(write.csv(data, connection, row.names = FALSE), finally = close(connection))
  }
  write_table(audit, file.path(out, "fit_diagnostics.csv"))
  intervals <- split(curves, interaction(curves$profile, curves$zi_target, curves$rho,
                                         curves$effect, drop = TRUE))
  rho_stats <- do.call(rbind, lapply(intervals, function(data) {
    data.frame(profile = data$profile[1L], zi_target = data$zi_target[1L],
      rho = data$rho[1L], effect = data$effect[1L], n_datasets = nrow(data),
      mean_estimate = mean(data$estimate), q10_estimate = quantile(data$estimate, .1, names = FALSE),
      q90_estimate = quantile(data$estimate, .9, names = FALSE),
      fraction_positive = mean(data$lower_95_hdi > 0))
  }))
  write_table(rho_stats, file.path(out, "rho_conditions.csv"))
}

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || identical(args, "all")) {
  source(file.path("R", "simulation_effects.R"))
  for (id in design$case_id) run_case(id)
  summarize_simulation()
} else if (identical(args, "summarize")) {
  summarize_simulation()
} else if (args[1L] == "fit" && length(args) %in% 2:3) {
  ids <- suppressWarnings(as.integer(args[-1L]))
  if (anyNA(ids) || any(!ids %in% design$case_id) || is.unsorted(ids)) {
    stop("Provide a case number or an increasing range within 1 through 3000.")
  }
  source(file.path("R", "simulation_effects.R"))
  for (id in seq.int(ids[1L], tail(ids, 1L))) run_case(id)
} else {
  stop("Usage: simulation.R [all | fit FIRST [LAST] | summarize]")
}

#!/usr/bin/env Rscript

source(file.path("R", "settings.R"))
source(file.path("R", "fit.R"))

out <- file.path("results", "synthetic")
row <- data.frame(case_id = 1L, profile = "balanced", zi_percent = 5L, replication = 1L)
data_path <- file.path(out, "input.RData")
generate_dataset(row, data_path, synthetic = TRUE)
data <- load_dataset(data_path)

fit <- fit_joint_model(data$classrooms, "simulation", 2026105011L,
                       niter = 400L, nburn = 200L, nthin = 10L, nprint = 0L)
source(file.path("R", "simulation_effects.R"))
sim <- evaluate_simulation(row, data, fit)
stopifnot(nrow(sim$baseline) == 15L, nrow(sim$sensitivity) == 95L)
write_table(sim$baseline, file.path(out, "simulation_effects.csv"))
write_table(sim$sensitivity, file.path(out, "simulation_sensitivity.csv"))

classrooms <- lapply(data$classrooms, function(x) {
  x$A_drink <- x$A_sim
  x$Y_drink <- x$Y_sim
  excluded <- outer(seq_len(nrow(x$A_all)) %% 2L, seq_len(nrow(x$A_all)) %% 2L, "==")
  x$A_drink[excluded] <- NA
  x$Y_drink[excluded] <- NA
  x
})
fit <- fit_joint_model(classrooms, "recens", 2026081901L,
                       niter = 400L, nburn = 200L, nthin = 10L, nprint = 0L)
source(file.path("R", "recens_effects.R"))
source(file.path("R", "network_ppc.R"))
source(file.path("R", "recens_diagnostics.R"))
recens <- recens_gcomp(classrooms, list(fit$result))
stopifnot(nrow(recens$baseline) == 45L, nrow(recens$sensitivity_summary) == 95L)
write_table(recens$baseline, file.path(out, "recens_effects.csv"))
write_table(recens$sensitivity_summary, file.path(out, "recens_sensitivity.csv"))
ppc <- network_ppc(classrooms, list(fit$result), n_draws_requested = 10L)
stopifnot(nrow(ppc) == 18L)
write_table(ppc, file.path(out, "network_ppc.csv"))

test_risk <- integrated_risks(c(-.5, .5), c(0, .5), .4, hermite$nodes, hermite$weights)
stopifnot(max(abs(test_risk - quadrature_risks(c(-.5, .5), c(0, .5), .4, TRUE)$risks)) < 1e-12)

png(file.path(out, "sensitivity.png"), width = 700, height = 450)
curve <- subset(recens$sensitivity_summary, effect == "NIE1")
plot(curve$rho, curve$mean_integrated, type = "l",
     xlab = "Disturbance correlation", ylab = "Equal-class NIE(1) (pp)")
abline(h = 0, lty = 2)
dev.off()
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
message("Synthetic example completed. Results: ", out)

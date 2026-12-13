bootstrap_mean <- function(x) {
  # Resample datasets to retain dependence among classroom estimates.
  values <- replicate(2000L, mean(sample(x, length(x), replace = TRUE)))
  c(mean = mean(x), lower = unname(quantile(values, 0.025)), upper = unname(quantile(values, 0.975)))
}

summarize_profile <- function(x, profile) {
  effects <- subset(x, effect %in% c("NDE0", "NDE1", "NIE0", "NIE1"))
  stopifnot(nrow(effects) > 0L)
  splits <- split(effects, interaction(effects$zi_code, effects$replication, effects$effect, drop = TRUE))
  replicates <- do.call(rbind, lapply(splits, function(rows) {
    stopifnot(!anyDuplicated(rows$class_index))
    data.frame(model = "latent_mstar", zi_code = rows$zi_code[1L],
      zi_target = rows$zi_target[1L], realized_zi = rows$realized_zi[1L],
      replication = rows$replication[1L], effect = rows$effect[1L],
      coverage = mean(rows$truth_in_95_hdi), mean_bias = mean(rows$bias),
      rmse = sqrt(mean(rows$bias^2)), mean_interval_width = mean(rows$upper_95_hdi - rows$lower_95_hdi),
      detection = mean(rows$interval_excludes_zero),
      mean_posterior_probability_positive = mean(rows$posterior_probability_positive))
  }))
  set.seed(2026081901L)
  splits <- split(replicates, interaction(replicates$zi_code, replicates$effect, drop = TRUE))
  summary <- do.call(rbind, lapply(splits, function(rows) {
    stopifnot(!anyDuplicated(rows$replication))
    coverage <- bootstrap_mean(rows$coverage)
    data.frame(model = rows$model[1L], zi_code = rows$zi_code[1L], zi_target = rows$zi_target[1L],
      mean_realized_zi = mean(rows$realized_zi), n_replications = nrow(rows), effect = rows$effect[1L],
      coverage = coverage["mean"], coverage_lower = coverage["lower"],
      coverage_upper = coverage["upper"], mean_bias = mean(rows$mean_bias),
      rmse = sqrt(mean(rows$rmse^2)), mean_interval_width = mean(rows$mean_interval_width),
      detection = mean(rows$detection),
      mean_posterior_probability_positive = mean(rows$mean_posterior_probability_positive),
      profile = profile, row.names = NULL)
  }))
  summary[order(summary$effect, summary$zi_target), ]
}


############################################################
# RECENS data preparation
############################################################

read_recens <- function(raw_dir = Sys.getenv("RECENS_DATA_DIR")) {
  if (!nzchar(raw_dir)) stop("Set RECENS_DATA_DIR to the extracted RECENS data directory.")
  student_file <- "RECENS_students_dataset_w1234.csv"
  if (!file.exists(file.path(raw_dir, student_file))) {
    raw_dir <- file.path(raw_dir, "RECENS_Wired_into_each_other-Data_files")
  }
  student <- read.csv(file.path(raw_dir, student_file))
  teacher <- read.csv(file.path(raw_dir, "RECENS_teachers_dataset_w1234.csv"))
  network_dir <- file.path(raw_dir, "RECENS_networks_dataset_w1234")
  if (!dir.exists(network_dir)) stop("The RECENS network directory is missing.")

  # Recode ethnicity and use home language for the specified missing responses.
  student$ethnic_1[student$ethnic_1 == 3] <- 2
  missing_ethnicity <- is.na(student$ethnic_1)
  language <- student$langsp_1[missing_ethnicity]
  student$ethnic_1[missing_ethnicity] <- ifelse(
    language %in% c(1, 2), 2, ifelse(language == 4, 1, NA)
  )

  teacher_assigned <- unique(teacher$class_1[which(!is.na(teacher$class_1) &
                                                     teacher$seatas_1 == 1)])
  required <- c("tryalc_1", "tryalc_2", "gender_1", "ethnic_1", "rhroom_1")
  keep <- with(student, participate1 == 1 & participate2 == 1 &
                 wasthere1 == 1 & wasthere2 == 1 & class_1 %in% teacher_assigned &
                 !class_1 %in% c(5300, 2600, 3600, 7600))
  eligible <- student[which(keep & complete.cases(student[required])), ]

  load_network <- function(wave, class_id, question, item, ids) {
    school_folder <- (as.numeric(class_id) %/% 1000) * 1000
    suffix <- if (wave == 1L) "" else paste0("_", wave, "h")
    stem <- if (nzchar(item)) paste(class_id, question, item, sep = "_") else
      paste(class_id, question, sep = "_")
    path <- file.path(network_dir, paste0("Wave", wave), school_folder, class_id,
                      question, paste0(stem, suffix, ".csv"))
    if (!file.exists(path)) return(NULL)
    mat <- as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
    common <- intersect(rownames(mat), ids)
    out <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
    out[common, common] <- mat[common, common, drop = FALSE]
    out
  }

  symmetrize <- function(mat) {
    out <- 1L * (((mat == 1) + (t(mat) == 1)) > 0)
    diag(out) <- 0L
    out
  }

  matching <- function(x) {
    out <- outer(x, x, function(a, b) as.numeric(a == b))
    diag(out) <- 0L
    out
  }

  classrooms <- list()
  for (class_id in unique(eligible$class_1)) {
    info <- eligible[eligible$class_1 == class_id, ]
    info <- info[order(info$idcode), ]
    ids <- as.character(info$idcode)
    n <- length(ids)
    if (n < 3L) next

    A <- load_network(1L, class_id, "14", "3", ids)
    if (is.null(A)) A <- matrix(0, n, n)
    A[is.na(A)] <- 0
    A <- symmetrize(A)
    prior <- load_network(1L, class_id, "14", "2", ids)
    if (is.null(prior)) {
      prior <- matrix(NA_real_, n, n)
    } else {
      prior[is.na(prior)] <- 0
      prior <- symmetrize(prior)
    }

    # Either friendship item can define the directed tie. Use the union of nominations.
    friendship <- function(scale, spend) {
      out <- matrix(0, n, n)
      if (!is.null(scale)) out[scale == 2] <- 1
      if (!is.null(spend)) out[spend == 1] <- 1
      symmetrize(out)
    }
    f1 <- friendship(load_network(1L, class_id, "15", "1", ids),
                     load_network(1L, class_id, "14", "6", ids))
    f2 <- friendship(load_network(2L, class_id, "11", "", ids),
                     load_network(2L, class_id, "10", "4", ids))
    D <- matrix(0, n, n)
    D[f1 == 1 & f2 == 0] <- -1
    D[f1 == 0 & f2 == 1] <- 1
    D[f1 == 1 & f2 == 1] <- 2

    # The outcome risk set includes dyads with discordant W1 drinking status.
    b1 <- as.integer(as.numeric(as.character(info$tryalc_1)) >= 3)
    b2 <- as.integer(as.numeric(as.character(info$tryalc_2)) >= 3)
    at_risk <- abs(outer(b1, b1, "-")) == 1
    Y <- matrix(NA_integer_, n, n)
    Y[at_risk] <- as.integer(outer(b2, b2, "*")[at_risk] == 1)
    A_risk <- matrix(NA_real_, n, n, dimnames = list(ids, ids))
    A_risk[at_risk] <- A[at_risk]

    classrooms[[as.character(class_id)]] <- list(
      D = D, Y_drink = Y, A_drink = A_risk, A_all = A,
      C = list(GENC = matching(info$gender_1), ETHNIC = matching(info$ethnic_1),
               OWNROOM = matching(info$rhroom_1), PRIOR_ACQ = prior),
      school_id = unique(info$school_1), class_id = class_id
    )
  }
  classrooms
}

swap_friendship_order <- function(classrooms) {
  lapply(classrooms, function(s) {
    D <- s$D
    s$D[D == 1] <- 2
    s$D[D == 2] <- 1
    s
  })
}

write_recens_descriptives <- function(classrooms, out) {
  rows <- patterns <- list()
  for (k in seq_along(classrooms)) {
    s <- classrooms[[k]]
    idx <- upper.tri(s$D)
    a <- s$A_all[idx]
    d <- s$D[idx]
    y <- s$Y_drink[idx]
    risk <- !is.na(y)
    stopifnot(all(s$A_drink[idx][risk] == a[risk]), all(is.na(s$A_drink[idx][!risk])),
              all(a %in% 0:1), all(d %in% -1:2), all(y[risk] %in% 0:1))
    rows[[k]] <- data.frame(class_index = k, class_id = s$class_id, school_id = s$school_id,
      students = nrow(s$A_all), network_dyads = sum(idx), risk_dyads = sum(risk),
      treated = sum(a[risk] == 1), untreated = sum(a[risk] == 0), events = sum(y[risk]),
      treated_events = sum(y[risk & a == 1]), untreated_events = sum(y[risk & a == 0]),
      d_m1 = sum(d == -1), d_0 = sum(d == 0), d_1 = sum(d == 1), d_2 = sum(d == 2))
    for (exposure in 0:1) {
      group <- a == exposure
      patterns[[length(patterns) + 1L]] <- data.frame(class_index = k, class_id = s$class_id,
        exposure = exposure, network_n = sum(group), risk_n = sum(risk & group),
        events = sum(y[risk & group]), d_m1 = sum(d[group] == -1), d_0 = sum(d[group] == 0),
        d_1 = sum(d[group] == 1), d_2 = sum(d[group] == 2))
    }
  }
  summary <- do.call(rbind, rows)
  stopifnot(nrow(summary) == 12L, length(unique(summary$school_id)) == 4L,
            sum(summary$students) == 241L, sum(summary$network_dyads) == 2445L,
            sum(summary$risk_dyads) == 1125L)
  write_table(summary, file.path(out, "class_summary.csv"))
  write_table(do.call(rbind, patterns), file.path(out, "observed_patterns.csv"))
}

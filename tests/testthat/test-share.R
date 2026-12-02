## Fitting to studies of the share of pharyngitis that is GAS

## Surveillance data with rates of pharyngitis by age in every week (high
## enough to exceed the GAS pharyngitis of the example parameters)
share_data <- function(n_week = 12) {
  set.seed(1)
  data <- data.frame(model_week = seq_len(n_week),
                     daily_pharyngitis_rate = 10,
                     scarlet_fever_cases = 100 + seq_len(n_week),
                     igas_inc = 90 + seq_len(n_week))
  groups <- ukhsa_age_group_names()
  for (i in seq_along(groups)) {
    data[[paste0("daily_pharyngitis_rate_", groups[[i]])]] <-
      100 * (10 * i + seq_len(n_week))
    data[[paste0("daily_scarlet_fever_rate_", groups[[i]])]] <-
      i + seq_len(n_week) / 10
  }
  data
}

share_studies <- function() {
  data.frame(age_start = c(0, 6, 16, 41, 0, 5),
             age_end = c(4, 10, 40, 100, 100, 14),
             N = c(200, 400, 1000, 300, 5000, 150),
             n = c(50, 180, 300, 60, 1400, 70))
}

## The model's share for each study, from a system with one particle
final_share <- function(sys) {
  state <- dust2::dust_unpack_state(sys, dust2::dust_system_state(sys))
  c(state$study_share)
}

## Model parameters for the age-structured model with studies
share_pars <- function(studies, ...) {
  pars <- example_helium_parameters()
  pars[names(list(...))] <- list(...)
  helium_create_transform(NULL)(c(pars, studies$parameters))
}

test_that("studies are prepared for the model", {
  data <- share_data()
  studies <- share_studies()
  groups <- helium_age_groups()
  x <- helium_studies(data, studies)
  expect_s3_class(x, "helium_studies")
  expect_equal(x$data, studies)
  expect_equal(x$model_week, 1:12)

  ## the mean observed rate, by UKHSA group and by model age group
  expect_equal(x$all_cause_rate,
               setNames(100 * (10 * 1:7 + 6.5), ukhsa_age_group_names()))
  p <- x$parameters
  expect_setequal(names(p), names(no_study_parameters(17)))
  expect_equal(p$n_study, 6)
  expect_equal(p$all_cause_rate * 1e5,
               rep(100 * (10 * 1:7 + 6.5), lengths(groups$idx_ukhsa)))

  ## every day of every week is counted
  expect_equal(p$share_window, rep(1, 84))

  ## the proportion of each model age group in each study
  w <- p$study_weight
  expect_equal(dim(w), c(6, 17))
  expect_equal(w[1, ], c(1, 1, rep(0, 15)))
  expect_equal(w[2, ], c(0, 0, 4 / 5, 1 / 5, rep(0, 13)))
  expect_equal(w[3, ], c(0, 0, 0, 0, 4 / 5, 1, 1, 1, 1, 1 / 5, rep(0, 7)))
  expect_equal(w[4, ], c(rep(0, 9), 4 / 5, rep(1, 7)))
  expect_equal(w[5, ], rep(1, 17))
  expect_equal(w[6, ], c(0, 0, 1, 1, rep(0, 13)))
  ## ages need not be whole years: from 0.5 to the end of the year of age 1
  ## is half of the first age group (under 1) and a quarter of the next (1-4)
  expect_equal(study_weight(data.frame(age_start = 0.5, age_end = 1), groups),
               matrix(c(0.5, 0.25, rep(0, 15)), 1))
  ## infants alone are the whole of the first age group, and no other
  expect_equal(study_weight(data.frame(age_start = 0, age_end = 0), groups),
               matrix(c(1, rep(0, 16)), 1))
})

test_that("the weeks used for the share can be chosen", {
  data <- share_data()
  x <- helium_studies(data, share_studies(), model_week = c(3:4, 9))
  expect_equal(x$model_week, c(3:4, 9))
  expect_equal(x$all_cause_rate,
               setNames(100 * (10 * 1:7 + 16 / 3), ukhsa_age_group_names()))
  ## week w is the seven days before day 7 * w; the vector starts at day 0
  days <- c(14:27, 56:62)
  expect_equal(which(x$parameters$share_window == 1), days + 1)
  expect_length(x$parameters$share_window, 84)

  ## by default, the weeks in which every age group has a rate
  data$daily_pharyngitis_rate_00[c(1, 12)] <- NA
  data$daily_pharyngitis_rate_75[6] <- NA
  x <- helium_studies(data, share_studies())
  expect_equal(x$model_week, c(2:5, 7:11))
  expect_equal(x$all_cause_rate[["15_44"]],
               mean(data$daily_pharyngitis_rate_15_44[c(2:5, 7:11)]))
  expect_equal(sum(x$parameters$share_window), 63)
})

test_that("studies are checked", {
  data <- share_data()
  studies <- share_studies()
  expect_error(helium_studies(data[names(data) != "model_week"], studies),
               "missing or misnamed data: model_week")
  expect_error(
    helium_studies(data[names(data) != "daily_pharyngitis_rate_75"], studies),
    "missing or misnamed data: daily_pharyngitis_rate_75")
  expect_error(helium_studies(data, studies[c("age_start", "N")]),
               "missing or misnamed columns in 'studies': age_end, n")
  expect_error(helium_studies(data, studies[0, ]),
               "'studies' must have at least one row")
  expect_error(helium_studies(data, transform(studies, age_start = -1)))
  expect_error(helium_studies(data, transform(studies, age_end = -1)),
               "'age_end' must not be less than 'age_start'")
  expect_error(helium_studies(data, transform(studies, n = N + 1)),
               "'n' must not be greater than 'N'")
  expect_error(helium_studies(data, transform(studies, N = N + 0.5)))
  expect_error(helium_studies(data, transform(studies, n = -1)))
  expect_error(helium_studies(data, studies, model_week = 13),
               "'model_week' must be one or more of the weeks in 'data'")
  expect_error(helium_studies(data, studies, model_week = integer(0)),
               "'model_week' must be one or more of the weeks in 'data'")
  expect_error(helium_studies(transform(data, model_week = model_week - 1),
                              studies, model_week = 0:3),
               "'model_week' must be at least 1")
  data$daily_pharyngitis_rate_01_04[2:3] <- NA
  expect_error(
    helium_studies(data, studies, model_week = 1:4),
    "the rate of pharyngitis is missing for some age groups in 2 of the weeks")
  expect_error(
    helium_studies(data, transform(studies, age_start = 101, age_end = 102)),
    "every study must include some of the ages in the model")
})

test_that("the model has no studies by default", {
  expect_equal(no_study_parameters(3),
               list(n_study = 1L, study_weight = matrix(0, 1, 3),
                    all_cause_rate = rep(0, 3), share_window = 0))
  for (n_group in c(1, 17)) {
    gas <- example_gas_parameters(n_group)
    pars <- model_parameters(gas, n_group = n_group)
    expect_equal(pars[names(no_study_parameters(n_group))],
                 no_study_parameters(n_group))
    y <- simulate_deterministic(pars, seq(0, 70, 7))
    expect_true(all(y$study_share == 0))
    expect_true(all(y$cum_gas_pharyngitis == 0))
    expect_true(all(y$cum_person_days == 0))
  }
  ## the etiologic fraction is not needed
  gas$phi_S <- NULL
  expect_equal(model_parameters(gas, n_group = 17)$phi_S, rep(1, 17))

  ## the parameters that describe studies are checked
  bad <- function(...) {
    gas[names(list(...))] <- list(...)
    model_parameters(gas, n_group = 17)
  }
  expect_error(bad(n_study = 2))
  expect_error(bad(n_study = 0))
  expect_error(bad(study_weight = matrix(0, 1, 16)))
  expect_error(bad(study_weight = matrix(2, 1, 17)))
  expect_error(bad(all_cause_rate = rep(0, 16)))
  expect_error(bad(all_cause_rate = rep(-1, 17)))
  expect_error(bad(share_window = c(0, 2)))
})

test_that("consultations are counted over the weeks chosen", {
  data <- share_data()
  weeks <- c(3:4, 9)
  studies <- helium_studies(data, share_studies(), model_week = weeks)
  pars <- share_pars(studies)
  times <- seq(0, 84, 7)
  y <- simulate_deterministic(pars, times)
  inc <- y$gas_pharyngitis_inc_by_group[, -1]

  ## the model's GAS pharyngitis, summed over the weeks chosen
  counted <- rep(0, 12)
  counted[weeks] <- 1
  expect_equal(y$cum_gas_pharyngitis[, -1],
               t(apply(inc, 1, function(x) cumsum(x * counted))))
  expect_true(all(y$cum_gas_pharyngitis[, 1:3] == 0))
  expect_true(all(y$cum_gas_pharyngitis[, 13] > 0))
  expect_equal(y$cum_gas_pharyngitis[, 5], y$cum_gas_pharyngitis[, 9])

  ## the person-days that they arise from, counted day by day
  daily <- simulate_deterministic(pars, 0:84)$N
  days <- c(outer(0:6, (weeks - 1) * 7, "+"))
  expect_equal(y$cum_person_days[, 13], rowSums(daily[, days + 1]))
  expect_true(all(y$cum_person_days[, 1:3] == 0))

  ## nothing is counted if no weeks are chosen
  pars$share_window <- rep(0, 84)
  y0 <- simulate_deterministic(pars, times)
  expect_true(all(y0$cum_gas_pharyngitis == 0))
  expect_true(all(y0$study_share == 0))
  ## counting has no effect on the epidemic
  expect_identical(y0$gas_pharyngitis_inc_by_group,
                   y$gas_pharyngitis_inc_by_group)
  expect_identical(y0$N, y$N)

  ## a window shorter than the run stays at its last value
  pars$share_window <- c(rep(0, 20), 1)
  y1 <- simulate_deterministic(pars, times)
  expect_true(all(y1$cum_gas_pharyngitis[, 3] == 0))
  expect_true(all(diff(y1$cum_person_days[1, 4:13]) > 0))
})

test_that("the share is GAS consultations over those observed", {
  data <- share_data()
  ## with a study of a single age group of the model (those aged 1-4)
  one_group <- data.frame(age_start = 1, age_end = 4, N = 100, n = 30)
  studies <- helium_studies(data, rbind(share_studies(), one_group),
                            model_week = 2:11)
  pars <- share_pars(studies)
  y <- simulate_deterministic(pars, seq(0, 84, 7))
  w <- pars$study_weight

  expected <- vapply(seq_len(13), function(t) {
    gas <- pars$p_T * w %*% y$cum_gas_pharyngitis[, t]
    all <- w %*% (y$cum_person_days[, t] * pars$all_cause_rate)
    ifelse(all > 0, gas / all, 0)
  }, numeric(7))
  expect_equal(y$study_share, expected)
  expect_true(all(y$study_share[, 13] > 0))
  expect_true(all(y$study_share[, 1:2] == 0))
  ## it is fixed once the last week has been counted
  expect_equal(y$study_share[, 12], y$study_share[, 13])

  ## in proportion to the probability of consulting, and inversely to the
  ## observed rate
  half <- simulate_deterministic(share_pars(studies, p_T = pars$p_T / 2),
                                 seq(0, 84, 7))
  expect_equal(half$study_share, y$study_share / 2)
  pars2 <- pars
  pars2$all_cause_rate <- pars$all_cause_rate * 4
  expect_equal(simulate_deterministic(pars2, seq(0, 84, 7))$study_share,
               y$study_share / 4)

  ## a study of all ages is between the lowest and highest of the age groups
  by_group <- pars$p_T * y$cum_gas_pharyngitis[, 13] /
    (y$cum_person_days[, 13] * pars$all_cause_rate)
  expect_gt(y$study_share[5, 13], min(by_group))
  expect_lt(y$study_share[5, 13], max(by_group))
  ## and a study of one age group has that group's share
  expect_equal(y$study_share[7, 13], by_group[[2]])
  ## and one of the two youngest groups (under 5) is between theirs
  expect_gt(y$study_share[1, 13], min(by_group[1:2]))
  expect_lt(y$study_share[1, 13], max(by_group[1:2]))
})

test_that("the share recovers a known etiologic fraction", {
  ## If the observed rate is the model's rate of GAS pharyngitis divided by
  ## a known fraction, the model's share is that fraction
  data <- share_data(26)
  groups <- helium_age_groups()
  fraction <- c(0.4, 0.3, 0.5, 0.2, 0.15, 0.1, 0.25)
  studies <- data.frame(age_start = c(0, 1, 5, 15, 45, 65, 75),
                        age_end = c(0, 4, 14, 44, 64, 74, 100),
                        N = 100, n = 20)
  pars <- share_pars(helium_studies(data, studies))
  y <- simulate_deterministic(pars, data$model_week * 7)
  for (i in seq_along(fraction)) {
    nm <- ukhsa_age_group_names()[[i]]
    data[[paste0("daily_pharyngitis_rate_", nm)]] <-
      c(y[[paste0("daily_gas_pharyngitis_rate_", nm)]]) / fraction[[i]]
  }
  weeks <- 5:26
  x <- helium_studies(data, studies, model_week = weeks)
  y <- simulate_deterministic(share_pars(x), data$model_week * 7)
  ## (not exact, as the mean of the weekly rates is not weighted by the
  ## population, which changes a little)
  expect_equal(y$study_share[, 26], fraction, tolerance = 0.02)

  ## a study that spans two age bands (1-4 and 5-14) lies between them,
  ## nearer the band with more consultations
  studies <- data.frame(age_start = 1, age_end = 14, N = 100, n = 20)
  x <- helium_studies(data, studies, model_week = weeks)
  y <- simulate_deterministic(share_pars(x), data$model_week * 7)
  n_all <- x$all_cause_rate[2:3] * c(sum(y$cum_person_days[2, 26]),
                                     sum(y$cum_person_days[3:4, 26]))
  expect_equal(y$study_share[1, 26], weighted.mean(fraction[2:3], n_all),
               tolerance = 0.02)
  expect_gt(y$study_share[1, 26], fraction[[2]])
  expect_lt(y$study_share[1, 26], fraction[[3]])
})

test_that("counting starts at day zero when there is a burn-in", {
  data <- share_data()
  studies <- helium_studies(data, share_studies(), model_week = 1:4)
  pars <- share_pars(studies)
  sys <- dust2::dust_system_create(model, pars, time = -28,
                                   deterministic = TRUE)
  dust2::dust_system_set_state_initial(sys)
  y <- dust2::dust_unpack_state(
    sys, dust2::dust_system_simulate(sys, seq(-28, 28, 7)))
  expect_true(all(y$cum_gas_pharyngitis[, 1:5] == 0))
  expect_true(all(y$cum_person_days[, 1:5] == 0))
  expect_true(all(y$cum_gas_pharyngitis[, 6:9] > 0))
  expect_equal(y$cum_gas_pharyngitis[, 9],
               rowSums(y$gas_pharyngitis_inc_by_group[, 6:9]))
})

test_that("data are prepared with studies", {
  data <- share_data()
  studies <- helium_studies(data, share_studies())
  x <- helium_prepare_data(data, studies)
  expect_s3_class(x, "dust_filter_data")
  x0 <- helium_prepare_data(data)
  expect_equal(names(x), names(x0))

  ## the model is not fitted to the rates of consultation for pharyngitis
  nms <- grep("^obs_daily_pharyngitis_rate", names(x), value = TRUE)
  expect_length(nms, 8)
  expect_true(all(is.na(x[nms])))
  expect_false(all(is.na(x0[nms])))
  ## other data are unchanged
  other <- setdiff(names(x), c(nms, model_study_data_names()))
  expect_equal(unclass(x)[other], unclass(x0)[other])

  ## the studies are at the last time only
  empty <- rep(NA_real_, 6)
  expect_equal(unclass(x$obs_study_positive),
               c(rep(list(empty), 11), list(studies$data$n)))
  expect_equal(unclass(x$study_tested),
               c(rep(list(empty), 11), list(studies$data$N)))
  ## and without studies there is one, with no data
  expect_equal(unclass(x0$obs_study_positive), rep(list(NA_real_), 12))
  expect_equal(unclass(x0$study_tested), rep(list(NA_real_), 12))
  expect_equal(unclass(hydrogen_prepare_data(
    data.frame(model_week = 1:2, daily_pharyngitis_rate = 1,
               daily_scarlet_fever_rate = 1, scarlet_fever_cases = 1,
               igas_inc = 1))$study_tested), rep(list(NA_real_), 2))

  expect_error(helium_prepare_data(data, share_studies()),
               "'studies' must be created by helium_studies()")
  expect_error(helium_filter(data, 1, studies = share_studies()),
               "'studies' must be created by helium_studies()")
})

test_that("studies are compared with the model's share", {
  data <- share_data()
  studies <- helium_studies(data, share_studies(), model_week = 2:11)
  pars <- share_pars(studies)
  x <- helium_prepare_data(data, studies)
  sys <- dust2::dust_system_create(model, pars, deterministic = TRUE)
  dust2::dust_system_set_state_initial(sys)
  dust2::dust_system_run_to_time(sys, 84)
  share <- final_share(sys)
  expect_length(share, 6)

  compare <- function(n = studies$data$n, N = studies$data$N, s = sys) {
    row <- data_row(x, 12)
    row$obs_study_positive <- as.numeric(n)
    row$study_tested <- as.numeric(N)
    dust2::dust_system_compare_data(s, row)
  }
  none <- compare(rep(NA, 6), rep(NA, 6))
  expect_true(is.finite(none))
  ## the rows without studies make the same comparison
  expect_equal(dust2::dust_system_compare_data(sys, data_row(x, 12)),
               compare())
  row11 <- data_row(x, 11)
  row11[names(data_row(x, 12))[!grepl("study", names(row11))]] <-
    data_row(x, 12)[!grepl("study", names(row11))]
  expect_equal(dust2::dust_system_compare_data(sys, row11), none)

  ## beta-binomial around the model's share, with the default variation
  n <- studies$data$n
  N <- studies$data$N
  expect_equal(compare() - none, sum(ll_studies(n, N, share, 0.01)))
  ## study by study; a missing study is skipped
  for (i in 1:6) {
    one <- replace(rep(NA, 6), i, n[[i]])
    expect_equal(compare(one) - none, ll_studies(n[[i]], N[[i]], share[[i]],
                                                 0.01))
  }
  ## best when the study agrees with the model
  agree <- compare(round(N * share))
  expect_gt(agree, compare(round(N * share * 0.5)))
  expect_gt(agree, compare(pmin(N, round(N * share * 2))))

  ## the variation between studies is a parameter
  for (rho in c(1e-4, 0.05, 0.5)) {
    pars$rho_share <- rho
    s <- dust2::dust_system_create(model, pars, deterministic = TRUE)
    dust2::dust_system_set_state_initial(s)
    dust2::dust_system_run_to_time(s, 84)
    expect_equal(compare(s = s) - compare(rep(NA, 6), rep(NA, 6), s),
                 sum(ll_studies(n, N, share, rho)))
  }
})

test_that("a share outside the unit interval is unlikely but possible", {
  data <- share_data()
  studies <- helium_studies(data, share_studies(), model_week = 2:11)
  x <- helium_prepare_data(data, studies)
  ll <- function(scale) {
    pars <- share_pars(studies)
    pars$all_cause_rate <- pars$all_cause_rate * scale
    sys <- dust2::dust_system_create(model, pars, deterministic = TRUE)
    dust2::dust_system_set_state_initial(sys)
    dust2::dust_system_run_to_time(sys, 84)
    list(share = final_share(sys),
         ll = dust2::dust_system_compare_data(sys, data_row(x, 12)))
  }
  ## far more GAS consultations than were observed for any cause
  high <- ll(1e-4)
  expect_true(all(high$share > 1))
  expect_true(is.finite(high$ll))
  ok <- ll(1)
  expect_true(all(ok$share < 1))
  expect_lt(high$ll, ok$ll - 100)
  ## and almost none
  low <- ll(1e6)
  expect_true(all(low$share < 1e-6))
  expect_true(is.finite(low$ll))
  expect_lt(low$ll, ok$ll - 100)
})

test_that("the filter is fitted to studies in place of weekly rates", {
  data <- share_data()
  studies <- helium_studies(data, share_studies(), model_week = 2:11)
  pars <- share_pars(studies)

  ## deterministic: the likelihood of the other data plus that of the studies
  unfilter <- helium_filter(data, 1, deterministic = TRUE, studies = studies)
  ll <- dust2::dust_likelihood_run(unfilter, pars)
  expect_true(is.finite(ll))

  other <- data
  other[grep("pharyngitis", names(other))] <- NA_real_
  ## (without studies, the model has parameters for none)
  pars_other <- helium_create_transform(NULL)(example_helium_parameters())
  ll_other <- dust2::dust_likelihood_run(
    helium_filter(other, 1, deterministic = TRUE), pars_other)
  y <- simulate_deterministic(pars, data$model_week * 7)
  ll_studies_expected <- sum(ll_studies(studies$data$n, studies$data$N,
                                        y$study_share[, 12], 0.01))
  expect_equal(ll, ll_other + ll_studies_expected)

  ## the weekly rates of pharyngitis themselves have no influence
  data2 <- data
  data2$daily_pharyngitis_rate <- data2$daily_pharyngitis_rate * 3
  expect_identical(
    dust2::dust_likelihood_run(
      helium_filter(data2, 1, deterministic = TRUE, studies = studies), pars),
    ll)
  ## but their level does, through the studies
  nms <- paste0("daily_pharyngitis_rate_", ukhsa_age_group_names())
  data2 <- data
  data2[nms] <- data2[nms] * 3
  studies2 <- helium_studies(data2, share_studies(), model_week = 2:11)
  expect_false(isTRUE(all.equal(
    dust2::dust_likelihood_run(
      helium_filter(data2, 1, deterministic = TRUE, studies = studies2),
      share_pars(studies2)),
    ll)))

  ## the likelihood is highest when the studies match the model's share
  matched <- share_studies()
  matched$n <- round(matched$N * y$study_share[, 12])
  ll_at <- function(p_T) {
    s <- helium_studies(data, matched, model_week = 2:11)
    f <- helium_filter(other, 1, deterministic = TRUE, studies = s)
    without <- example_helium_parameters()
    without$p_T <- p_T
    dust2::dust_likelihood_run(f, share_pars(s, p_T = p_T)) -
      dust2::dust_likelihood_run(
        helium_filter(other, 1, deterministic = TRUE),
        helium_create_transform(NULL)(without))
  }
  scale <- c(0.5, 0.8, 1, 1.25, 2)
  lls <- vapply(scale * pars$p_T, ll_at, numeric(1))
  expect_equal(which.max(lls), 3)

  ## stochastic
  filter <- helium_filter(data, 5, seed = 1L, studies = studies)
  ll1 <- dust2::dust_likelihood_run(filter, pars)
  expect_true(is.finite(ll1))
  expect_identical(
    dust2::dust_likelihood_run(
      helium_filter(data, 5, seed = 1L, studies = studies), pars),
    ll1)
  expect_equal(ll1, ll, tolerance = 0.05)

  ## the parameters of the studies must match the data
  expect_error(dust2::dust_likelihood_run(
    unfilter, share_pars(helium_studies(data, share_studies()[1:3, ]))))
})

test_that("studies are fitted through the packer", {
  data <- share_data()
  studies <- helium_studies(data, share_studies(), model_week = 2:11)
  pars <- example_helium_parameters()
  nms <- c("beta", "p_T", "rho_share")
  fixed <- c(pars[setdiff(names(pars), c(nms, "q_F"))], studies$parameters)
  packer <- helium_packer(nms, NULL, fixed = fixed)
  p <- packer$unpack(c(pars$beta, pars$p_T, 0.05))
  expect_equal(p$rho_share, 0.05)
  expect_equal(p[names(studies$parameters)], studies$parameters)

  unfilter <- helium_filter(data, 1, deterministic = TRUE, studies = studies)
  likelihood <- dust2::dust_likelihood_monty(
    unfilter, packer, save_trajectories = helium_saved_states())
  expect_true("study_share" %in% helium_saved_states())
  x <- c(pars$beta, pars$p_T, 0.05)
  ll <- monty::monty_model_density(likelihood, x)
  expect_equal(ll, dust2::dust_likelihood_run(unfilter, p))
  expect_false(ll == monty::monty_model_density(
    likelihood, c(pars$beta, pars$p_T, 0.2)))

  ## the studies of the etiologic fraction are then left out of the
  ## likelihood of the time-invariant data
  df <- data.frame(age_start = c(0, 5), age_end = c(4, 9), N = 1e3, n = 1e2)
  both <- create_constant_log_likelihood(
    list(etiologic_fraction = df, asymptomatic_carriage = df))
  carriage <- create_constant_log_likelihood(list(asymptomatic_carriage = df))
  coefs <- helium_get_spline_coefficients(c("phi_S", "prev_A"), pars)
  expect_equal(
    carriage(pars),
    sum(dbinom(df$n, df$N, log = TRUE, mean_age_spline(
      df$age_start, df$age_end, coefs$prev_A, age_spline_gamma_dist))))
  expect_lt(both(pars), carriage(pars))
  ## and the spline of the etiologic fraction is not needed
  expect_equal(carriage(pars[!grepl("phi_S", names(pars))]), carriage(pars))
})

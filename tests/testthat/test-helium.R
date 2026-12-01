test_that("helium age groups are parametrised correctly", {
  groups <- helium_age_groups()
  expect_equal(17L, groups$n_group)
  expect_equal(length(groups$age_start), groups$n_group)
  expect_equal(length(groups$age_end), groups$n_group)
  expect_true(all(groups$age_end > groups$age_start))
  expect_equivalent(unlist(groups$idx_ukhsa), seq_len(groups$n_group))

  ## infants, then those aged 1-4, then bands of five years to 75 and over
  expect_equal(groups$age_start[1:2], c(0, 1))
  expect_equal(groups$age_end[1:2], c(1, 5))
  width <- groups$age_end - groups$age_start
  expect_equal(width, c(1, 4, rep(5, 14), 25))
  ## each starts where the one before ends
  expect_equal(groups$age_start[-1], groups$age_end[-groups$n_group])

  ## the UKHSA bands are named after the ages of their groups
  expect_equal(names(groups$idx_ukhsa), ukhsa_age_group_names())
  expect_equal(names(groups$idx_ukhsa),
               c("00", "01_04", "05_14", "15_44", "45_64", "65_74", "75"))
  first <- vapply(groups$idx_ukhsa, function(i) min(groups$age_start[i]),
                  numeric(1))
  last <- vapply(groups$idx_ukhsa, function(i) max(groups$age_end[i]) - 1,
                 numeric(1))
  expect_equal(unname(first), c(0, 1, 5, 15, 45, 65, 75))
  expect_equal(unname(last), c(0, 4, 14, 44, 64, 74, 99))
})

test_that("the UKHSA bands are a parameter of the model", {
  groups <- helium_age_groups()
  band <- helium_ukhsa_band(groups$n_group)
  expect_equal(dim(band), c(7, 17))
  ## every age group is in one band: that of idx_ukhsa
  expect_equal(colSums(band), rep(1, 17))
  for (b in seq_along(groups$idx_ukhsa)) {
    expect_equal(which(band[b, ] == 1), groups$idx_ukhsa[[b]])
  }
  ## without the age groups of helium there are no bands
  for (n_group in c(1, 3, 16, 18)) {
    expect_equal(helium_ukhsa_band(n_group), matrix(0, 7, n_group))
  }

  ## these are the default
  for (n_group in c(1, 16, 17)) {
    pars <- model_parameters(example_gas_parameters(n_group))
    expect_equal(pars$ukhsa_band, helium_ukhsa_band(n_group))
  }
  expect_equal(
    helium_create_transform(NULL)(example_helium_parameters())$ukhsa_band,
    band)

  ## one that is given is kept, and must have a row for each band and a
  ## column for each age group
  gas <- example_gas_parameters(2)
  gas$phi_S <- c(0.2, 0.6)
  gas$ukhsa_band <- rbind(0, 0, c(1, 1), 0, 0, 0, c(0, 1))
  dem <- demographic_parameters(2)
  dem$alpha <- 0
  dem$omega[] <- 0
  pars <- model_parameters(gas, demographic_pars = dem)
  expect_equal(pars$ukhsa_band, gas$ukhsa_band)
  bad <- function(band) {
    gas$ukhsa_band <- band
    model_parameters(gas, demographic_pars = dem)
  }
  expect_error(bad(matrix(0, 6, 2)), "'ukhsa_band' must be of dimension 7, 2")
  expect_error(bad(matrix(0, 7, 3)), "'ukhsa_band' must be of dimension 7, 2")
  ## and the model itself needs one of that size
  pars_bad <- pars
  pars_bad$ukhsa_band <- matrix(0, 6, 2)
  expect_error(dust2::dust_system_create(model, pars_bad), "ukhsa_band")

  ## the outputs by band are over the age groups in each band (which are
  ## the same size here), and zero for a band with none
  y <- simulate_deterministic(pars, c(0, 7, 14))
  expect_equal(y$etiologic_fraction_05_14[-1], rep(0.4, 2))
  expect_equal(y$etiologic_fraction_75[-1], rep(0.6, 2))
  expect_equal(y$scarlet_fever_inc_05_14, colSums(y$scarlet_fever_inc_by_group))
  expect_equal(y$scarlet_fever_inc_75, y$scarlet_fever_inc_by_group[2, ])
  expect_equal(y$daily_gas_pharyngitis_rate_05_14,
               y$daily_gas_pharyngitis_rate)
  expect_true(all(y$daily_gas_pharyngitis_rate_75[-1] > 0))
  expect_true(all(y$daily_scarlet_fever_rate_75[-1] > 0))
  for (b in c("00", "01_04", "15_44", "45_64", "65_74")) {
    for (nm in c("etiologic_fraction_", "scarlet_fever_inc_",
                 "daily_scarlet_fever_rate_", "daily_gas_pharyngitis_rate_")) {
      expect_true(all(y[[paste0(nm, b)]] == 0), label = paste0(nm, b))
    }
  }
  ## and all are zero without the age groups of helium
  y <- simulate_deterministic(example_parameters(16), c(0, 7, 14))
  by_band <- grep("_[0-9]+$", names(y), value = TRUE)
  expect_length(by_band, 4 * 7)
  for (nm in by_band) {
    expect_true(all(y[[nm]] == 0), label = nm)
  }
})

test_that("helium_saved_states", {
  nms <- helium_saved_states()
  expect_equal(nms, unique(nms))

  ## all are states of the model
  sys <- dust2::dust_system_create(
    model, example_parameters(helium_age_groups()$n_group))
  expect_true(all(nms %in% names(dust2::dust_unpack_index(sys))))

  ## includes the modelled equivalent of everything we fit to
  fitted <- sub("pharyngitis", "gas_pharyngitis", helium_fitted_states())
  expect_true(all(fitted %in% nms))
})

test_that("helium_compare", {
  transform <- helium_create_transform(NULL)
  pars <- transform(example_helium_parameters())
  sys <- system_at_week(pars)
  full_state <- system_state(sys)
  groups <- names(helium_age_groups()$idx_ukhsa)
  nms <- c("scarlet_fever_cases", "igas_inc", "daily_gas_pharyngitis_rate",
           "etiologic_fraction",
           paste0("etiologic_fraction_", groups),
           paste0("daily_gas_pharyngitis_rate_", groups),
           paste0("daily_scarlet_fever_rate_", groups))
  state <- full_state[nms, ]

  sf_rate <- state[grep("daily_sca", rownames(state)), 3]
  phi_S <- state[grep("^etio", rownames(state)), 3]
  pharyngitis_rate <- state[grep("^daily_gas", rownames(state)), 3] / phi_S
  names(pharyngitis_rate) <- gsub("gas_", "", names(pharyngitis_rate))

  observed <- as.list(c(state[c("scarlet_fever_cases", "igas_inc"), 3],
                        sf_rate, pharyngitis_rate))

  ## The R and compiled versions draw their (tiny) exponential noise from
  ## different random number streams
  tolerance <- 1e-5

  ll <- helium_compare(state, observed, pars)

  expect_equal(length(ll), ncol(state))
  ## a worse fit: every modelled quantity (but not the etiologic fractions,
  ## which are proportions) is five times too large
  worse <- state
  is_fraction <- grepl("^etiologic_fraction", rownames(state))
  worse[!is_fraction, ] <- worse[!is_fraction, ] * 5
  expect_true(all(ll > helium_compare(worse, observed, pars)))
  expect_equal(compare_compiled(sys, observed, helium_prepare_data), ll,
               tolerance = tolerance)
  expect_equal(
    compare_compiled(sys, observed, helium_prepare_data, state * 5),
    helium_compare(state * 5, observed, pars), tolerance = tolerance)
  compare_compiled(sys, observed, helium_prepare_data, state)

  # check loglikelihood is maximised at data point in univariate sensitivity
  # analysis
  idx <- grep("^N", rownames(state), invert = TRUE, value = TRUE)
  x <- seq(0.5, 1.5, length.out = 101)

  for (i in idx) {
    tmp <- matrix(state[, 3], nrow = nrow(state), ncol = 101,
                  dimnames = list(rownames(state), NULL))
    tmp[i, ] <- tmp[i, ] * x

    y <- helium_compare(tmp, observed, pars)
    expect_equal(max(y), y[x == 1], tolerance = 1 / sqrt(pars$exp_noise))
  }

  # fits use aggregate data when pharyngitis by age is all NA
  observed_agg <-
    replace(observed, grep("daily_pharyngitis_rate_", names(observed)), NA)
  observed_none <-
    replace(observed, grep("daily_pharyngitis_rate", names(observed)), NA)
  expect_equal(
    helium_compare(state, observed_agg, pars),
    helium_compare(state, observed_none, pars) +
    ll_pharyngitis(observed$daily_pharyngitis_rate,
                   state["daily_gas_pharyngitis_rate", ],
                   state["etiologic_fraction", ], pars$k_gp),
    tolerance = tolerance)
  expect_equal(
    compare_compiled(sys, observed_agg, helium_prepare_data),
    helium_compare(state, observed_agg, pars), tolerance = tolerance)
  expect_equal(
    compare_compiled(sys, observed_none, helium_prepare_data),
    helium_compare(state, observed_none, pars), tolerance = tolerance)

  # NA data returns 0
  observed_empty <- replace(observed, seq_along(observed), NA)
  expect_equal(helium_compare(state, observed_empty, pars),
               rep(0, ncol(state)))
  expect_equal(compare_compiled(sys, observed_empty, helium_prepare_data),
               rep(0, ncol(state)))
  expect_error(helium_compare(state, unname(observed), pars),
               "missing or misnamed data")

  expect_error(helium_compare(state, observed, example_parameters(1)))
})

test_that("create_constant_log_likelihood", {
  df <- data.frame(age_start = seq(0, 20, 5),
                   age_end = seq(4, 24, 5),
                   N = 1e3)
  data <- list(etiologic_fraction = df,
               asymptomatic_carriage = df)
  pars <- list(b0_phi_S = 5, b1_phi_S = 2, b2_phi_S = 0.2,
               b0_prev_A = 10, b1_prev_A = 3, b2_prev_A = 0.3)

  coefs <- helium_get_spline_coefficients(c("phi_S", "prev_A"), pars)
  phi_S <- mean_age_spline(df$age_start, df$age_end, coefs$phi_S,
                           age_spline_gamma_dist)
  prev_A <- mean_age_spline(df$age_start, df$age_end, coefs$prev_A,
                           age_spline_gamma_dist)
  data$etiologic_fraction$n <- round(df$N * phi_S)
  data$asymptomatic_carriage$n <- round(df$N * prev_A)
  constant_ll <- create_constant_log_likelihood(data)

  # check likelihood is maximised at true parameters
  x <- seq(0.6, 1.4, length.out = 101)
  for (i in seq_along(pars)) {
    y <- sapply(x, function(x) {
      pars[[i]] <- pars[[i]] * x
      constant_ll(pars)
    })
    expect_equal(which.max(y), which(x == 1))
  }
})

test_that("helium_prepare_data", {
  data <- example_helium_data()
  x <- helium_prepare_data(data)
  expect_s3_class(x, "dust_filter_data")
  expect_equal(x$time, data$model_week * 7)
  expect_equal(names(x), c("time", paste0("obs_", model_data_names()),
                 model_count_data_names(), model_study_data_names()))

  ## the all-age scarlet fever rate is not fitted in the helium model
  expect_true(all(is.na(x$obs_daily_scarlet_fever_rate)))
  ## the all-age pharyngitis rate is only used where there is none by age
  expect_equal(x$obs_daily_pharyngitis_rate, c(rep(NA, 5), 15))
  expect_equal(x$obs_daily_pharyngitis_rate_75, c(5:9, NA))
  ## there are rates for infants, and for those aged 1-4
  for (nm in c("pharyngitis_rate_00", "pharyngitis_rate_01_04",
               "scarlet_fever_rate_00", "scarlet_fever_rate_01_04")) {
    expect_equal(x[[paste0("obs_daily_", nm)]], data[[paste0("daily_", nm)]])
  }
  expect_false("obs_daily_pharyngitis_rate_04" %in% names(x))
  expect_equal(x$obs_igas_inc, data$igas_inc)

  expect_error(helium_prepare_data(data[names(data) != "igas_inc"]),
               "missing or misnamed data: igas_inc")
  expect_error(helium_prepare_data(data[names(data) != "model_week"]),
               "missing or misnamed data: model_week")
})

test_that("helium_filter", {
  data <- example_helium_data()
  transform <- helium_create_transform(NULL)
  pars <- transform(example_helium_parameters())

  filter <- helium_filter(data, 3, seed = 1L)
  expect_s3_class(filter, "dust_likelihood")
  expect_false(filter$deterministic)
  expect_equal(filter$n_particles, 3)
  ll <- dust2::dust_likelihood_run(filter, pars)
  expect_true(is.finite(ll))

  ## same seed gives same result, different seed does not
  filter2 <- helium_filter(data, 3, seed = 1L)
  expect_identical(dust2::dust_likelihood_run(filter2, pars), ll)
  filter3 <- helium_filter(data, 3, seed = 2L)
  expect_false(dust2::dust_likelihood_run(filter3, pars) == ll)

  ## deterministic likelihood is the sum of the comparison over the data
  unfilter <- helium_filter(data, 3, deterministic = TRUE)
  expect_true(unfilter$deterministic)
  ll_det <- dust2::dust_likelihood_run(unfilter, pars)
  expect_identical(dust2::dust_likelihood_run(unfilter, pars), ll_det)

  x <- helium_prepare_data(data)
  sys <- dust2::dust_system_create(model, pars, deterministic = TRUE)
  dust2::dust_system_set_state_initial(sys)
  expected <- 0
  for (i in seq_len(nrow(x))) {
    dust2::dust_system_run_to_time(sys, x$time[[i]])
    expected <- expected + dust2::dust_system_compare_data(
      sys, data_row(x, i))
  }
  expect_equal(ll_det, expected)
})

test_that("helium_constant_likelihood", {
  df <- data.frame(age_start = c(0, 5), age_end = c(4, 9), N = 1e3, n = 1e2)
  constant_data <- list(etiologic_fraction = df, asymptomatic_carriage = df)
  pars <- example_helium_parameters()
  nms <- grep("^b[0-9]_|^q_F_", names(pars), value = TRUE)
  packer <- helium_packer(nms, NULL,
                          fixed = pars[setdiff(names(pars), c(nms, "q_F"))])

  likelihood <- helium_constant_likelihood(constant_data, packer)
  expect_s3_class(likelihood, "monty_model")
  expect_equal(likelihood$parameters, nms)

  x <- packer$pack(pars)
  expected <- create_constant_log_likelihood(constant_data)(pars)
  expect_equal(monty::monty_model_density(likelihood, x), expected)

  ## does not depend on the calling environment
  make <- function() {
    data <- constant_data
    helium_constant_likelihood(data, packer)
  }
  expect_equal(monty::monty_model_density(make(), x), expected)

  ## can be combined with the filter and a prior to give a posterior
  filter <- helium_filter(example_helium_data(), 3, deterministic = TRUE)
  ll <- dust2::dust_likelihood_monty(filter, packer)
  posterior <- ll + likelihood
  expect_equal(
    monty::monty_model_density(posterior, x),
    dust2::dust_likelihood_run(filter, packer$unpack(x)) +
      monty::monty_model_density(likelihood, x))
})

test_that("helium_create_transform", {
  n_group <- helium_age_groups()$n_group
  dem_pars <- list(N0 = seq_len(n_group),
                   alpha = 1,
                   omega = seq(0.1, 0.3, length.out = n_group),
                   r_age = 2,
                   gamma = matrix(0, n_group, n_group))
  transform <- helium_create_transform(dem_pars)
  gas_pars <- example_helium_parameters()
  pars <- transform(gas_pars)

  expect_equal(names(pars), unique(names(pars)))
  ## rates of leaving the population are passed to the model as a matrix,
  ## and a single rate of ageing as that rate for every age group
  dem_pars$omega <- matrix(dem_pars$omega, ncol = 1)
  dem_pars$r_age <- rep(2, n_group)
  expect_equal(pars[names(dem_pars)], dem_pars)

  ## a rate of ageing for each age group is passed on as it is
  dem_pars$r_age <- 1 / (52 * with(helium_age_groups(), age_end - age_start))
  expect_equal(helium_create_transform(dem_pars)(gas_pars)$r_age,
               dem_pars$r_age)
})

test_that("helium_packer", {
  n_group <- helium_age_groups()$n_group
  dem_pars <- list(N0 = seq_len(n_group) * 100,
                   alpha = 1,
                   omega = seq(0.1, 0.3, length.out = n_group),
                   r_age = 2,
                   gamma = matrix(0, n_group, n_group))
  transform <- helium_create_transform(dem_pars)
  gas_pars <- example_helium_parameters()
  nms <- c("beta", "sigma", "b0_phi_S", "k_gp", "k_hpr", "delta_A")
  fixed <- gas_pars[setdiff(names(gas_pars), c(nms, "q_F"))]

  packer <- helium_packer(nms, dem_pars, fixed)
  expect_equal(packer$names(), nms)

  x <- c(1, 0.5, 6, 0.7, 0.2, 20)
  pars <- packer$unpack(x)
  expected <- transform(c(setNames(as.list(x), nms), fixed))
  expect_mapequal(pars, expected)

  ## fitted values reach the model unchanged
  expect_equal(unlist(pars[nms]), setNames(x, nms))
  expect_equal(packer$pack(pars), x)

  ## and the result can be used to run the model
  y <- model_simulate(pars, 7)
  expect_true(all(y >= 0))
})

test_that("packer errors if the transform changes a fitted parameter", {
  transform <- function(pars) {
    pars$a <- pars$a * 2
    pars$c <- 1
    pars
  }
  packer <- create_packer(c("a", "b"), transform)
  expect_error(packer$unpack(c(1, 2)),
               "transform must not change the value of: a")

  packer <- create_packer(c("a", "b"), function(pars) c(pars, list(c = 1)),
                          fixed = list(d = 4))
  expect_equal(packer$unpack(c(1, 2)), list(a = 1, b = 2, d = 4, c = 1))
})

test_that("helium can be compared with scarlet fever consultation counts", {
  transform <- helium_create_transform(NULL)
  pars <- transform(example_helium_parameters())
  pars$k_gp_sf <- 0.2
  sys <- system_at_week(pars)
  groups <- names(helium_age_groups()$idx_ukhsa)
  nms <- c("scarlet_fever_cases", "igas_inc", "daily_gas_pharyngitis_rate",
           "etiologic_fraction",
           paste0("etiologic_fraction_", groups),
           paste0("daily_gas_pharyngitis_rate_", groups),
           paste0("daily_scarlet_fever_rate_", groups))
  state <- system_state(sys)[nms, ]
  observed <- as.list(c(state[c("scarlet_fever_cases", "igas_inc"), 3],
                        daily_pharyngitis_rate = 30))
  observed[paste0("daily_pharyngitis_rate_", groups)] <- NA
  observed[paste0("daily_scarlet_fever_rate_", groups)] <- NA
  ll0 <- helium_compare(state, observed, pars)

  exposure <- 5 * 320 * c(0.012, 0.048, 0.12, 0.38, 0.26, 0.1, 0.08)
  rate <- state[paste0("daily_scarlet_fever_rate_", groups), 3]
  observed[paste0("gp_exposure_", groups)] <- exposure
  observed[paste0("scarlet_fever_consultations_", groups)] <-
    round(rate * exposure * 1.5)
  ll <- helium_compare(state, observed, pars)
  expect_true(all(ll < ll0))
  expect_equal(compare_compiled(sys, observed, helium_prepare_data), ll,
               tolerance = 1e-5)

  ## a stream with no exposure is skipped
  observed$gp_exposure_01_04 <- NA
  ll1 <- helium_compare(state, observed, pars)
  expect_true(all(ll1 > ll))
  expect_equal(compare_compiled(sys, observed, helium_prepare_data), ll1,
               tolerance = 1e-5)
  ## the all-age count is not fitted in the helium model
  observed$scarlet_fever_consultations <- 50
  observed$gp_exposure <- 1600
  expect_equal(compare_compiled(sys, observed, helium_prepare_data), ll1,
               tolerance = 1e-5)
})

test_that("an age spline can have a level away from its peak", {
  pars <- example_helium_parameters()
  transform <- helium_create_transform(NULL)
  groups <- helium_age_groups()

  p3 <- transform(pars)
  ## given out of order, to check that the coefficients are sorted
  p4 <- transform(c(list(b3_phi_S = 0.1), pars))
  coefs <- c(pars$b0_phi_S, pars$b1_phi_S, pars$b2_phi_S)
  expect_equal(p3$phi_S,
               mean_age_spline(groups$age_start, groups$age_end - 1, coefs,
                               age_spline_gamma_dist))
  expect_equal(p4$phi_S,
               mean_age_spline(groups$age_start, groups$age_end - 1,
                               c(coefs, 0.1), age_spline_gamma_dist))
  ## the oldest are at the level, the peak is unchanged, others are raised
  expect_equal(p4$phi_S[[groups$n_group]], 0.1, tolerance = 1e-3)
  expect_true(all(p4$phi_S >= p3$phi_S))
  expect_true(all(p4$phi_S <= pars$b2_phi_S))
  expect_identical(p4$prev_A, p3$prev_A)

  ## and it is used in the likelihood of the studies of etiologic fraction
  df <- data.frame(age_start = c(0, 5, 20, 60), age_end = c(4, 14, 59, 90),
                   N = 1e3)
  truth <- c(list(b3_phi_S = 0.1), pars)
  data <- list(etiologic_fraction = df, asymptomatic_carriage = df)
  data$etiologic_fraction$n <- round(df$N * mean_age_spline(
    df$age_start, df$age_end, c(coefs, 0.1), age_spline_gamma_dist))
  data$asymptomatic_carriage$n <- 100
  ll <- create_constant_log_likelihood(data)
  x <- seq(0.6, 1.4, length.out = 101)
  y <- vapply(x, function(x) {
    truth$b3_phi_S <- truth$b3_phi_S * x
    ll(truth)
  }, numeric(1))
  expect_equal(which.max(y), which(x == 1))
})

test_that("studies can vary around the proportion expected", {
  n <- c(0, 3, 10, 40, 50)
  N <- rep(50, 5)
  p <- c(0.1, 0.2, 0.3, 0.6, 0.9)

  ## binomial with no variation between studies
  expect_equal(ll_studies(n, N, p), dbinom(n, N, p, log = TRUE))
  expect_equal(ll_studies(n, N, p, 0), dbinom(n, N, p, log = TRUE))
  expect_equal(ll_studies(n, N, p, 1e-9), dbinom(n, N, p, log = TRUE),
               tolerance = 1e-6)
  expect_error(ll_studies(n, N, p, -0.1))
  expect_error(ll_studies(n, N, p, 1.1))

  ## a proper distribution with the mean and variance intended
  for (rho in c(0.01, 0.1, 0.5)) {
    for (q in c(0.05, 0.4)) {
      x <- 0:30
      d <- exp(ll_studies(x, rep(30, 31), rep(q, 31), rho))
      expect_equal(sum(d), 1)
      expect_equal(sum(x * d), 30 * q)
      expect_equal(sum((x - 30 * q)^2 * d),
                   30 * q * (1 - q) * (1 + 29 * rho))
    }
  }
  ## with rho = 1 every person in a study has the same result
  d <- exp(ll_studies(0:10, rep(10, 11), rep(0.3, 11), 1 - 1e-12))
  expect_equal(d[c(1, 11)], c(0.7, 0.3), tolerance = 1e-6)
  expect_equal(sum(d[2:10]), 0, tolerance = 1e-6)

  ## a proportion of zero or one allows only none or all positive
  expect_equal(ll_studies(c(0, 1, 5, 4), rep(5, 4), c(0, 0, 1, 1), 0.1),
               c(0, -Inf, 0, -Inf))

  ## a large study is worth no more than 1 / rho independent people: the
  ## likelihood of the proportion flattens as the study grows
  width <- function(N, rho) {
    q <- seq(0.01, 0.99, 0.001)
    ll <- ll_studies(rep(0.3 * N, length(q)), rep(N, length(q)), q, rho)
    diff(range(q[ll > max(ll) - 2]))
  }
  expect_lt(width(1e5, NULL), 0.01)
  expect_gt(width(1e5, 0.02), 0.2)
  expect_equal(width(1e5, 0.02), width(1e7, 0.02), tolerance = 0.01)
  expect_gt(width(1e5, 0.02), width(100, NULL))
  expect_gt(width(100, 0.02), width(100, NULL))
})

test_that("variation between studies is used in the constant likelihood", {
  df <- data.frame(age_start = seq(0, 20, 5), age_end = seq(4, 24, 5),
                   N = c(50, 200, 1e3, 1e4, 1e5))
  pars <- list(b0_phi_S = 5, b1_phi_S = 2, b2_phi_S = 0.2,
               b0_prev_A = 10, b1_prev_A = 3, b2_prev_A = 0.3)
  coefs <- helium_get_spline_coefficients(c("phi_S", "prev_A"), pars)
  phi_S <- mean_age_spline(df$age_start, df$age_end, coefs$phi_S,
                           age_spline_gamma_dist)
  prev_A <- mean_age_spline(df$age_start, df$age_end, coefs$prev_A,
                            age_spline_gamma_dist)
  data <- list(etiologic_fraction = cbind(df, n = round(df$N * phi_S * 1.3)),
               asymptomatic_carriage = cbind(df, n = round(df$N * prev_A)))
  ll <- create_constant_log_likelihood(data)

  parts <- function(rho_phi_S = NULL, rho_prev_A = NULL) {
    c(sum(ll_studies(data$etiologic_fraction$n, df$N, phi_S, rho_phi_S)),
      sum(ll_studies(data$asymptomatic_carriage$n, df$N, prev_A,
                     rho_prev_A)))
  }
  expect_equal(ll(pars), sum(parts()))
  expect_equal(ll(c(pars, rho_phi_S = 0.05)), sum(parts(0.05)))
  expect_equal(ll(c(pars, rho_prev_A = 0.1)), sum(parts(NULL, 0.1)))
  expect_equal(ll(c(pars, rho_phi_S = 0.05, rho_prev_A = 0.1)),
               sum(parts(0.05, 0.1)))

  ## studies that disagree with the model are far more likely once they
  ## are allowed to vary, and there is a best amount of variation
  expect_gt(ll(c(pars, rho_phi_S = 0.05)), ll(pars) + 100)
  rho <- 10^seq(-4, -0.5, length.out = 50)
  y <- vapply(rho, function(r) ll(c(pars, rho_phi_S = r)), numeric(1))
  expect_true(which.max(y) > 1 && which.max(y) < length(rho))

  ## the parameter reaches the likelihood through the packer
  all_pars <- example_helium_parameters()
  all_pars[names(pars)] <- pars
  nms <- c(names(pars), "q_F_2014", "q_F_2020", "rho_phi_S")
  packer <- helium_packer(
    nms, NULL, fixed = all_pars[setdiff(names(all_pars), c(nms, "q_F"))])
  likelihood <- helium_constant_likelihood(data, packer)
  x <- c(unlist(all_pars[setdiff(nms, "rho_phi_S")], use.names = FALSE), 0.05)
  expect_equal(monty::monty_model_density(likelihood, x), sum(parts(0.05)))
})

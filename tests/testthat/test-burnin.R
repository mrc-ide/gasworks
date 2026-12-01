## Starting the model before day zero, so that it settles before the period
## of interest

test_that("the burn-in is a whole number of weeks", {
  expect_equal(assert_burnin(0), 0)
  expect_equal(assert_burnin(364), 364)
  expect_error(assert_burnin(-7),
               "'burnin' must be greater than or equal to 0")
  expect_error(assert_burnin(3.5), "'burnin' must be an integer")
  expect_error(assert_burnin(10),
               "'burnin' must be a whole number of weeks")
  expect_error(assert_burnin(c(7, 14)), "'burnin' must be of length 1")

  pars <- example_parameters()
  expect_error(model_simulate(pars, 7, burnin = 10),
               "'burnin' must be a whole number of weeks")
  data <- data.frame(model_week = 1:2, scarlet_fever_cases = 250,
                     igas_inc = 40, daily_pharyngitis_rate = 10,
                     daily_scarlet_fever_rate = 0.2)
  expect_error(hydrogen_filter(data, 3, burnin = -7),
               "'burnin' must be greater than or equal to 0")
  expect_error(hydrogen_filter(data, 3, deterministic = TRUE, burnin = 1),
               "'burnin' must be a whole number of weeks")
})

test_that("the starting position applies at the start of the burn-in", {
  pars <- example_parameters()
  y <- model_simulate(pars, c(-28, 0), n_particles = 3, seed = 1L,
                      burnin = 28)
  expect_true(all(y["U", , 1] == c(pars$U0)))
  expect_true(all(y["A", , 1] == c(pars$A0)))
  expect_true(all(y["R", , 1] == c(pars$R0)))
  expect_true(all(y[c("E", "S1", "S2", "P", "F1", "F2"), , 1] == 0))
  ## by day zero, there is symptomatic infection
  expect_true(all(y[c("E", "S1", "S2", "P", "F1", "F2"), , 2] > 0))
  expect_true(all(y["igas_inc", , 2] > 0))

  ## no burn-in is the default
  y0 <- model_simulate(pars, 0, n_particles = 3, seed = 1L)
  expect_true(all(y0["U", , 1] == c(pars$U0)))
  expect_identical(model_simulate(pars, 0, n_particles = 3, seed = 1L,
                                  burnin = 0), y0)
})

test_that("a burn-in is the same as starting earlier, if nothing varies", {
  ## With no seasonality and constant births and reporting, the model does
  ## not depend on the time, so a model with a burn-in of four weeks is the
  ## model without one, four weeks later
  check <- function(pars) {
    expect_equal(pars$sigma, 0)
    times <- c(0, 7, 14, 70)
    y <- model_simulate(pars, times + 28, deterministic = TRUE)
    y_burnin <- model_simulate(pars, times, deterministic = TRUE,
                               burnin = 28)
    expect_equal(y_burnin, y, tolerance = 1e-12)
    expect_true(all(y["infections_inc", 1, ] > 0))

    ## the same random numbers give the same result
    y <- model_simulate(pars, times + 28, n_particles = 3, seed = 1L)
    y_burnin <- model_simulate(pars, times, n_particles = 3, seed = 1L,
                               burnin = 28)
    expect_identical(y_burnin, y)
  }

  gas_pars <- example_gas_parameters()
  gas_pars$sigma <- 0
  check(model_parameters(gas_pars))

  ## with exposure classes and age groups
  gas_pars <- example_gas_parameters(3)
  gas_pars$sigma <- 0
  gas_pars$n_class <- 3
  gas_pars$eta_U <- 0.7
  gas_pars$eta_S <- 0.5
  check(model_parameters(gas_pars))
})

test_that("transmission follows the season through the burn-in", {
  pars <- example_parameters()
  expect_gt(pars$sigma, 0)
  times <- seq(-27, 371)
  y <- model_simulate(pars, times, deterministic = TRUE, burnin = 28)
  ## the transmission rate at each step is that of the day before
  expected <- pars$beta *
    (1 + pars$sigma * cos(2 * pi * (times - 1 - pars$t_s) / 365.25))
  expect_equal(y["beta_t", 1, ], expected, tolerance = 1e-12)
  expect_gt(diff(range(expected)), pars$beta)

  ## and so is the same, on a given day, whether or not there is a burn-in
  y0 <- model_simulate(pars, 1:371, deterministic = TRUE)
  expect_equal(y0["beta_t", 1, ], y["beta_t", 1, times >= 1],
               tolerance = 1e-12)
  ## while the state is not
  expect_false(isTRUE(all.equal(y0["A", 1, ], y["A", 1, times >= 1])))
})

test_that("births and reporting are held at their first values", {
  gas_pars <- example_gas_parameters()
  ## the probability of reporting scarlet fever, by day from day zero
  gas_pars$q_F <- c(0.5, rep(1, 20))
  gas_pars$p_F <- 0.2
  dem_pars <- demographic_parameters(1)
  ## births per week, by day from day zero
  dem_pars$alpha <- c(7000, rep(14000, 20))
  pars <- model_parameters(gas_pars, demographic_pars = dem_pars)

  y <- model_simulate(pars, c(-7, 0, 7, 14), deterministic = TRUE,
                      burnin = 14)
  ## 1,000 births a day before day zero and on it, and 2,000 after
  expect_equal(y["births_inc", 1, ], c(7000, 7000, 1000 + 6 * 2000, 14000))
  ## half of cases reported before day zero, and all of them after
  expect_true(all(y["scarlet_fever_inc", 1, ] > 100))
  expect_equal(y["scarlet_fever_cases", 1, 1:2],
               round(y["scarlet_fever_inc", 1, 1:2] * 0.5))
  expect_equal(y["scarlet_fever_cases", 1, 3:4],
               round(y["scarlet_fever_inc", 1, 3:4]))

  ## without a burn-in, the series are used from their first values
  y0 <- model_simulate(pars, c(0, 7, 14), deterministic = TRUE)
  expect_equal(y0["births_inc", 1, ], c(0, 1000 + 6 * 2000, 14000))
})

test_that("weekly counts cover the same weeks with a burn-in", {
  pars <- example_parameters()
  y <- model_simulate(pars, -14:14, n_particles = 2, seed = 1L, burnin = 14)
  times <- -14:14
  weekly <- y["igas_inc", , ]
  ## counts are reset at the start of each week, and build up through it
  expect_true(all(weekly[, times %% 7 == 1] <= weekly[, times %% 7 == 0][, -1]))
  expect_true(all(apply(weekly[, times %in% 1:7], 1, diff) >= 0))
  expect_true(all(apply(weekly[, times %in% -6:0], 1, diff) >= 0))
  expect_true(all(weekly[, times == 1] < weekly[, times == 0]))
  expect_true(all(weekly[, times == -6] < weekly[, times == -7]))
})

test_that("filters can be run with a burn-in", {
  gas_pars <- example_gas_parameters()
  gas_pars$beta <- 0.3
  gas_pars$prev_A <- 0.05
  gas_pars$k_gp <- 2
  pars <- model_parameters(gas_pars)
  data <- data.frame(model_week = 1:4,
                     scarlet_fever_cases = c(250, 260, 270, 280),
                     igas_inc = c(40, 45, 50, 55),
                     daily_pharyngitis_rate = c(10, 11, 12, 13),
                     daily_scarlet_fever_rate = c(0.2, 0.25, 0.3, 0.35))

  ## the deterministic likelihood is the sum of the comparison over the
  ## data, for a model started at the beginning of the burn-in
  unfilter <- hydrogen_filter(data, 1, deterministic = TRUE, burnin = 56)
  ll <- dust2::dust_likelihood_run(unfilter, pars)
  x <- hydrogen_prepare_data(data)
  sys <- dust2::dust_system_create(model, pars, time = -56,
                                   deterministic = TRUE)
  dust2::dust_system_set_state_initial(sys)
  expected <- 0
  for (i in seq_len(nrow(x))) {
    dust2::dust_system_run_to_time(sys, x$time[[i]])
    expected <- expected + dust2::dust_system_compare_data(
      sys, as.list(x[i, names(x) != "time"]))
  }
  expect_equal(ll, expected)
  expect_true(is.finite(ll))

  ## it differs from that with no burn-in, which is the default
  unfilter0 <- hydrogen_filter(data, 1, deterministic = TRUE)
  ll0 <- dust2::dust_likelihood_run(unfilter0, pars)
  expect_false(isTRUE(all.equal(ll, ll0)))
  expect_identical(
    dust2::dust_likelihood_run(
      hydrogen_filter(data, 1, deterministic = TRUE, burnin = 0), pars),
    ll0)

  ## the particle filter
  filter <- hydrogen_filter(data, 10, seed = 1L, burnin = 56)
  ll <- dust2::dust_likelihood_run(filter, pars)
  expect_true(is.finite(ll))
  expect_identical(
    dust2::dust_likelihood_run(
      hydrogen_filter(data, 10, seed = 1L, burnin = 56), pars), ll)
  expect_false(
    dust2::dust_likelihood_run(hydrogen_filter(data, 10, seed = 1L), pars) ==
      ll)

  ## the age-structured model, with exposure classes
  gas_pars <- example_helium_parameters()
  gas_pars$n_class <- 3
  gas_pars$eta_U <- 0.8
  pars <- helium_create_transform(NULL)(gas_pars)
  data <- example_helium_data()
  ll <- dust2::dust_likelihood_run(
    helium_filter(data, 1, deterministic = TRUE, burnin = 28), pars)
  ll0 <- dust2::dust_likelihood_run(
    helium_filter(data, 1, deterministic = TRUE), pars)
  expect_true(is.finite(ll))
  expect_false(isTRUE(all.equal(ll, ll0)))
  expect_true(is.finite(dust2::dust_likelihood_run(
    helium_filter(data, 3, seed = 1L, burnin = 28), pars)))
})

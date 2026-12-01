test_that("exit rates reproduce the size of a single population", {
  population <- matrix(c(1e6, 1.02e6, 0.99e6, 1.05e6), 1)
  time <- c(0, 365, 730, 1096)
  alpha <- c(rep(200, 400), rep(150, 400))
  omega <- demographic_exit_rates(population, time, alpha)
  expect_equal(dim(omega), c(1, 1096))
  ## constant between observations
  expect_equal(unique(c(omega)), omega[1, c(1, 366, 731)])

  dem_pars <- list(N0 = 1e6, alpha = alpha, omega = omega, r_age = 0,
                   gamma = matrix(1e-6))
  pars <- model_parameters(no_gas_parameters(1), demographic_pars = dem_pars)
  y <- model_simulate(pars, time, seed = 1L, deterministic = TRUE)
  expect_equal(y["N", 1, ], population[1, ], tolerance = 5e-4)

  ## the last rate is used after the last observation
  y <- model_simulate(pars, c(1096, 1097), seed = 1L, deterministic = TRUE)
  expect_equal(y["N", 1, 2] - y["N", 1, 1],
               150 / 7 - omega[1, 1096] / 7 * y["N", 1, 1], tolerance = 0.01)
})

test_that("exit rates reproduce the size of each age group", {
  set.seed(1)
  n_group <- 4
  time <- c(0, 365, 731, 1096)
  population <- matrix(1e6 * runif(n_group * 4, 0.8, 1.2), n_group)
  alpha <- round(seq(4000, 3000, length.out = 1200))
  r_age <- 1 / (5 * 52)
  omega <- demographic_exit_rates(population, time, alpha, r_age)
  expect_equal(dim(omega), c(n_group, 1096))

  dem_pars <- list(N0 = round(population[, 1]), alpha = alpha, omega = omega,
                   r_age = r_age,
                   gamma = matrix(1e-6, n_group, n_group))
  pars <- model_parameters(no_gas_parameters(n_group),
                           demographic_pars = dem_pars)
  y <- model_simulate(pars, time, seed = 1L, deterministic = TRUE)
  n <- y[grep("^N[0-9]+$", rownames(y)), 1, ]
  expect_equal(unname(n), population, tolerance = 5e-4)
})

test_that("exit rates allow for a rate of ageing for each age group", {
  set.seed(1)
  n_group <- 4
  time <- c(0, 365, 731, 1096)
  population <- matrix(1e6 * runif(n_group * 4, 0.8, 1.2), n_group)
  alpha <- round(seq(4000, 3000, length.out = 1200))

  ## a single rate is that rate for every age group
  expect_identical(
    demographic_exit_rates(population, time, alpha, rep(1 / 260, n_group)),
    demographic_exit_rates(population, time, alpha, 1 / 260))
  ## and the rate for the last age group is not used
  expect_identical(
    demographic_exit_rates(population, time, alpha, c(rep(1 / 260, 3), 9)),
    demographic_exit_rates(population, time, alpha, 1 / 260))
  expect_error(demographic_exit_rates(population, time, alpha, c(0.1, 0.2)))
  expect_error(
    demographic_exit_rates(population, time, alpha, c(0.1, 0.1, 0.1, -1)))

  ## age groups that are 1, 4, 5 and 5 years wide
  r_age <- 1 / (52 * c(1, 4, 5, 5))
  omega <- demographic_exit_rates(population, time, alpha, r_age)
  expect_equal(dim(omega), c(n_group, 1096))
  expect_false(isTRUE(all.equal(
    omega, demographic_exit_rates(population, time, alpha, 1 / 260))))

  dem_pars <- list(N0 = round(population[, 1]), alpha = alpha, omega = omega,
                   r_age = r_age,
                   gamma = matrix(1e-6, n_group, n_group))
  pars <- model_parameters(no_gas_parameters(n_group),
                           demographic_pars = dem_pars)
  y <- model_simulate(pars, time, seed = 1L, deterministic = TRUE)
  n <- y[grep("^N[0-9]+$", rownames(y)), 1, ]
  expect_equal(unname(n), population, tolerance = 5e-4)
})

test_that("constant exit rates can be given as a vector", {
  dem_pars <- demographic_parameters(2)
  dem_pars$omega <- c(0.001, 0.002)
  pars <- model_parameters(no_gas_parameters(2), demographic_pars = dem_pars)
  expect_equal(pars$omega, matrix(c(0.001, 0.002), 2, 1))

  dem_pars$omega <- matrix(c(0.001, 0.002), 2, 5)
  pars2 <- model_parameters(no_gas_parameters(2), demographic_pars = dem_pars)
  y <- model_simulate(pars, c(0, 70), seed = 1L, deterministic = TRUE)
  y2 <- model_simulate(pars2, c(0, 70), seed = 1L, deterministic = TRUE)
  expect_identical(y, y2)
})

test_that("exit rates must have a row for each age group", {
  dem_pars <- demographic_parameters(2)
  dem_pars$omega <- matrix(0, 3, 1)
  expect_error(
    model_parameters(no_gas_parameters(2), demographic_pars = dem_pars),
    "'omega' must be a matrix with a row for each age group")
})

test_that("demographic_exit_rates checks its arguments", {
  expect_error(demographic_exit_rates(1:2, c(0, 1), 0), "must be a matrix")
  expect_error(demographic_exit_rates(matrix(1, 1, 3), c(0, 1), 0),
               "a column for each")
  expect_error(demographic_exit_rates(matrix(1, 1, 2), c(1, 2), 0),
               "must increase from zero")
  expect_error(demographic_exit_rates(matrix(0:1, 1, 2), c(0, 2), 0),
               "must be positive")
})

## Contact that falls in school holidays

## Parameters for the age-structured model in which most contact between
## those aged 5-14 (and some of their contact with adults) is at school
school_gas_pars <- function(...) {
  gas <- example_gas_parameters(17)
  gas$beta <- 0.4
  gamma <- demographic_parameters(17)$gamma
  gamma_school <- gamma * 0
  ## (age groups 3:4 are those aged 5-14, and 9:10 those aged 35-44)
  gamma_school[3:4, 3:4] <- 0.8 * gamma[3:4, 3:4]
  gamma_school[3:4, 9:10] <- gamma_school[9:10, 3:4] <- 0.2 * gamma[3:4, 9:10]
  gas$gamma_school <- gamma_school
  gas[names(list(...))] <- list(...)
  gas
}

school_pars <- function(...) {
  model_parameters(school_gas_pars(...), n_group = 17)
}

## The same model with a different contact matrix and no school holidays
reduced_pars <- function(scale, ...) {
  gas <- school_gas_pars(...)
  dem <- demographic_parameters(17)
  dem$gamma <- dem$gamma - scale * gas$gamma_school
  gas$gamma_school <- NULL
  gas$school_open <- NULL
  gas$kappa_school <- NULL
  model_parameters(gas, demographic_pars = dem, n_group = 17)
}

epidemic <- function(y) {
  y[c("U", "A", "E", "S", "P", "F", "N", "infections_inc",
      "gas_pharyngitis_inc_by_group", "igas_inc")]
}

test_that("school holidays have no effect by default", {
  for (n_group in c(1, 17)) {
    pars <- model_parameters(example_gas_parameters(n_group),
                             n_group = n_group)
    expect_equal(pars$gamma_school, matrix(0, n_group, n_group))
    expect_equal(pars$school_open, 1)
    expect_equal(pars$kappa_school, 0)
  }
  times <- seq(0, 70, 7)
  base <- simulate_deterministic(reduced_pars(0), times)

  ## no contacts are lost, whatever the calendar
  closed <- c(rep(0, 30), rep(1, 20), rep(0, 30))
  expect_identical(
    simulate_deterministic(school_pars(school_open = closed), times), base)
  expect_identical(
    simulate_deterministic(
      school_pars(school_open = closed, kappa_school = 0), times),
    base)
  ## schools never close
  expect_identical(
    simulate_deterministic(
      school_pars(school_open = rep(1, 80), kappa_school = 1), times),
    base)
  ## no contacts are made at school
  expect_identical(
    simulate_deterministic(
      school_pars(school_open = closed, kappa_school = 1,
                  gamma_school = matrix(0, 17, 17)), times),
    base)
})

test_that("the parameters for school holidays are checked", {
  gamma <- demographic_parameters(17)$gamma
  expect_error(school_pars(gamma_school = matrix(0, 16, 17)))
  expect_error(school_pars(gamma_school = -gamma))
  expect_error(school_pars(gamma_school = gamma * 1.01),
               "'gamma_school' must not be greater than 'gamma'")
  expect_error(school_pars(school_open = c(0, 1.5)))
  expect_error(school_pars(school_open = -1))
  expect_error(school_pars(kappa_school = 1.1))
  expect_error(school_pars(kappa_school = -0.1))
  expect_error(school_pars(kappa_school = c(0.1, 0.2)))
  expect_silent(school_pars(gamma_school = gamma, school_open = c(0, 0.5, 1),
                            kappa_school = 1))
})

test_that("closed schools remove a proportion of school contacts", {
  times <- seq(0, 70, 7)
  ## closed throughout, losing all, or part, of the contacts at school
  for (kappa in c(1, 0.4)) {
    expect_equal(
      epidemic(simulate_deterministic(
        school_pars(school_open = 0, kappa_school = kappa), times)),
      epidemic(simulate_deterministic(reduced_pars(kappa), times)),
      tolerance = 1e-12)
  }
  ## a proportion of schools closed
  expect_equal(
    epidemic(simulate_deterministic(
      school_pars(school_open = 0.25, kappa_school = 0.8), times)),
    epidemic(simulate_deterministic(reduced_pars(0.75 * 0.8), times)),
    tolerance = 1e-12)

  ## fewer infections, most of all in those aged 5-14
  open <- simulate_deterministic(reduced_pars(0), times)
  shut <- simulate_deterministic(
    school_pars(school_open = 0, kappa_school = 1), times)
  total <- function(y) rowSums(y$gas_pharyngitis_inc_by_group)
  ratio <- total(shut) / total(open)
  expect_true(all(ratio < 1))
  expect_true(all(ratio[3:4] < min(ratio[-(3:4)])))
  expect_lt(sum(shut$infections_inc), sum(open$infections_inc))
  ## and more are lost the larger the proportion of contacts
  part <- simulate_deterministic(
    school_pars(school_open = 0, kappa_school = 0.5), times)
  expect_true(all(total(shut) < total(part)))
  expect_true(all(total(part) < total(open)))
})

test_that("the school calendar is followed day by day", {
  days <- 0:42
  open <- simulate_deterministic(reduced_pars(0), days)
  shut <- simulate_deterministic(reduced_pars(1), days)

  ## closed for the first two weeks: as if closed throughout until day 14
  calendar <- c(rep(0, 14), rep(1, 14))
  y <- simulate_deterministic(
    school_pars(school_open = calendar, kappa_school = 1), days)
  at <- function(y, i) {
    lapply(epidemic(y), function(x) {
      array(x, c(length(x) / length(days), length(days)))[, i]
    })
  }
  expect_equal(at(y, 1:15), at(shut, 1:15), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(at(y, 16), at(shut, 16))))
  ## then the epidemic among children recovers towards that with no closure
  children <- function(y, i) sum(y$E[3:4, , , i])
  expect_lt(children(y, 15), children(open, 15))
  expect_gt(children(y, 43) / children(open, 43),
            children(y, 15) / children(open, 15))

  ## open for two weeks, then closed: as if open throughout until day 14;
  ## the last value of the calendar applies after it ends
  y <- simulate_deterministic(
    school_pars(school_open = c(rep(1, 14), 0), kappa_school = 1), days)
  expect_equal(at(y, 1:15), at(open, 1:15), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(at(y, 16), at(open, 16))))
  long <- simulate_deterministic(
    school_pars(school_open = c(rep(1, 14), rep(0, 60)), kappa_school = 1),
    days)
  expect_identical(y, long)

  ## the first value applies during a burn-in
  run <- function(pars) {
    sys <- dust2::dust_system_create(model, pars, time = -14,
                                     deterministic = TRUE)
    dust2::dust_system_set_state_initial(sys)
    dust2::dust_unpack_state(
      sys, dust2::dust_system_simulate(sys, c(-14, -7, 0, 1, 2, 14)))
  }
  y <- run(school_pars(school_open = c(0, rep(1, 20)), kappa_school = 1))
  always <- run(reduced_pars(1))
  expect_equal(lapply(epidemic(y), function(x) x[seq_len(length(x) / 6 * 4)]),
               lapply(epidemic(always),
                      function(x) x[seq_len(length(x) / 6 * 4)]),
               tolerance = 1e-12)
  expect_false(isTRUE(all.equal(y$E, always$E)))
})

test_that("the stochastic model follows the school calendar", {
  times <- seq(0, 70, 7)
  calendar <- c(rep(1, 14), rep(0, 60))
  pars <- school_pars(school_open = calendar, kappa_school = 1)
  y <- simulate_unpacked(pars, times, n_particles = 20)
  y2 <- simulate_unpacked(pars, times, n_particles = 20)
  expect_identical(y, y2)
  open <- simulate_unpacked(reduced_pars(0), times, n_particles = 20)
  ## the same until schools close (with the same seed), fewer cases after
  expect_identical(y$E[, , , , 1:3], open$E[, , , , 1:3])
  cases <- function(y) sum(y$gas_pharyngitis_inc_by_group[3:4, , 6:11])
  expect_lt(cases(y), cases(open))
  expect_true(all(y$U >= 0))
})

test_that("the starting position uses the mean contact over the calendar", {
  gamma <- demographic_parameters(17)$gamma
  pars <- school_gas_pars()
  pars$gamma <- gamma
  expect_equal(mean_contact(pars[names(pars) != "gamma_school"]), gamma)
  expect_equal(mean_contact(pars), gamma)
  pars$school_open <- c(1, 1, 1, 0)
  expect_equal(mean_contact(pars), gamma)
  pars$kappa_school <- 0.6
  expect_equal(mean_contact(pars), gamma - 0.6 * 0.25 * pars$gamma_school)
  pars$school_open <- 0.5
  expect_equal(mean_contact(pars), gamma - 0.6 * 0.5 * pars$gamma_school)

  ## the spread between exposure classes at the start is that of a model
  ## with the mean contact matrix
  calendar <- rep(c(1, 1, 0), 30)
  ## (in the example population only the youngest age group is replenished,
  ## so only there is the spread between classes not all in the last; most
  ## of its contact is taken to be at school, and transmission is low)
  args <- list(n_class = 3, eta_U = 0.5, eta_S = 0.6, beta = 0.02,
               gamma_school = 0.8 * gamma)
  with_holidays <- do.call(school_pars, c(args, list(
    school_open = calendar, kappa_school = 0.9)))
  averaged <- do.call(reduced_pars, c(list(0.9 / 3), args))
  never <- do.call(reduced_pars, c(list(0), args))
  for (nm in c("U0", "A0", "E0", "S0", "P0", "F0")) {
    expect_identical(with_holidays[[nm]], averaged[[nm]])
  }
  expect_false(identical(with_holidays$U0, never$U0))
  ## fewer of the youngest have been infected than if schools never closed
  expect_gt(with_holidays$U0[1, 1], never$U0[1, 1])
  expect_lt(with_holidays$U0[1, 3], never$U0[1, 3])
})

test_that("the effect of school holidays can be fitted", {
  pars <- example_helium_parameters()
  school <- list(gamma_school = school_gas_pars()$gamma_school,
                 school_open = c(rep(1, 14), rep(0, 14), rep(1, 14)))
  nms <- c("beta", "kappa_school")
  fixed <- c(pars[setdiff(names(pars), c(nms, "q_F"))], school)
  packer <- helium_packer(nms, NULL, fixed = fixed)
  p <- packer$unpack(c(0.3, 0.7))
  expect_equal(p$kappa_school, 0.7)
  expect_equal(p[names(school)], school)

  data <- example_helium_data()
  unfilter <- helium_filter(data, 1, deterministic = TRUE)
  ll <- vapply(c(0, 0.5, 1), function(kappa) {
    dust2::dust_likelihood_run(unfilter, packer$unpack(c(0.3, kappa)))
  }, numeric(1))
  expect_true(all(is.finite(ll)))
  expect_length(unique(ll), 3)
  ## with no effect, as if there were no school contacts
  none <- helium_packer("beta", NULL,
                        fixed = pars[setdiff(names(pars), c("beta", "q_F"))])
  expect_identical(
    ll[[1]],
    dust2::dust_likelihood_run(helium_filter(data, 1, deterministic = TRUE),
                               none$unpack(0.3)))
})

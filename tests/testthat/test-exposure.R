## Exposure classes: partial immunity that accumulates with infection.
##
## The tests are in four parts:
## 1. the structure of the model: who moves between classes, and when
## 2. the effect of the classes on infection and symptoms
## 3. the parameters, and the initial distribution between classes
## 4. fitting: transforms, packers and filters

## A population with no births, deaths or ageing, so that people only move
## between compartments through infection
closed_demography <- function(n_group = 1, n = 1e6) {
  list(N0 = rep(n, n_group), alpha = 0, omega = rep(0, n_group), r_age = 0,
       gamma = matrix(1 / (n * n_group), n_group, n_group))
}

## A population of four age groups (of 20 years) that is at its demographic
## equilibrium: births balance deaths, which are all in the oldest group
stable_demography <- function() {
  r_age <- 1 / (20 * 52)
  births <- 10000
  n <- round(births / r_age)
  list(N0 = rep(n, 4), alpha = births, omega = c(0, 0, 0, r_age),
       r_age = r_age, gamma = matrix(1 / (4 * n), 4, 4))
}

## GAS parameters with partial immunity only (no period of complete
## immunity) and no seasonality; arguments replace the defaults
exposure_gas_parameters <- function(n_group = 1, n_class = 3, ...) {
  pars <- example_gas_parameters(n_group)
  pars$sigma <- 0
  pars$prev_R <- rep(0, n_group)
  pars$delta_R <- 0
  pars$p_R <- 0
  pars$n_class <- n_class
  modifyList(pars, list(...))
}

exposure_parameters <- function(n_group = 1, n_class = 3, ...,
                                demographic_pars = closed_demography(n_group)) {
  model_parameters(exposure_gas_parameters(n_group, n_class, ...),
                   demographic_pars = demographic_pars)
}

## Remove everybody from the initial state, so that a test can put people
## exactly where it wants them
clear_initial <- function(pars) {
  for (nm in c("U0", "A0", "E0", "S0", "P0", "F0", "R0")) {
    pars[[nm]][] <- 0
  }
  pars
}

infected_compartments <- c("A", "E", "S", "P", "F", "R")

## ---------------------------------------------------------------------------
## 1. Structure

test_that("the model has a dimension for the exposure class", {
  pars <- exposure_parameters(n_group = 2, n_class = 3)
  y <- simulate_unpacked(pars, c(0, 7), n_particles = 4)

  ## group x class (x stage) x particle x time
  expect_equal(dim(y$U), c(2, 3, 4, 2))
  expect_equal(dim(y$A), c(2, 3, pars$k_A, 4, 2))
  expect_equal(dim(y$S), c(2, 3, pars$k_S, 4, 2))
  expect_equal(dim(y$F), c(2, 3, pars$k_F, 4, 2))
  expect_equal(dim(y$R), c(2, 3, pars$k_R, 4, 2))
  expect_equal(dim(y$prev_class), c(2, 3, 4, 2))
  ## quantities that are not divided by class keep their shape
  expect_equal(dim(y$N), c(2, 4, 2))
  expect_equal(dim(y$prev_A), c(2, 4, 2))
  expect_equal(dim(y$gas_pharyngitis_inc_by_group), c(2, 4, 2))
})

test_that("a single class is the default, and has no effect", {
  pars <- example_parameters()
  expect_equal(pars$n_class, 1)
  expect_equal(pars$rel_susceptibility, 1)
  expect_equal(pars$p_symptoms, matrix(0.6, 1, 1))
  expect_equal(pars$p_scarlet_fever, matrix(0.001, 1, 1))
  expect_equal(dim(pars$U0), c(1, 1))
  expect_equal(dim(pars$S0), c(1, 1, pars$k_S))

  ## state names are those of the model without classes
  y <- model_simulate(pars, 7)
  expect_true(all(model_compartments() %in% rownames(y)))
  expect_true(all(y["prev_class", , ] == 1))
})

test_that("classes that have no effect do not change the dynamics", {
  ## With the same susceptibility and symptoms in every class, the totals
  ## over the classes must be those of the model with a single class. Both
  ## partial and complete immunity are in use here.
  compare <- function(n_group, demographic_pars, tolerance,
                      tolerance_leavers = tolerance) {
    gas_pars <- example_gas_parameters(n_group)
    gas_pars$prev_A <- seq(0.05, 0.15, length.out = n_group)
    times <- seq(0, 364, by = 7)

    pars1 <- model_parameters(gas_pars, demographic_pars = demographic_pars)
    ## the same people, in four classes, in different shares by age group
    gas_pars$n_class <- 4
    pars4 <- model_parameters(gas_pars, demographic_pars = demographic_pars)
    expect_equal(pars4$rel_susceptibility, rep(1, 4))
    expect_equal(pars4$p_symptoms, matrix(gas_pars$p_S, n_group, 4))
    expect_equal(pars4$p_scarlet_fever, matrix(gas_pars$p_F, n_group, 4))
    share <- matrix(c(4, 3, 2, 1), n_group, 4, byrow = TRUE) +
      seq_len(n_group) - 1
    share <- share / rowSums(share)
    pars4$U0[] <- split_by_proportion(pars1$U0[, 1], share)
    pars4$A0[, , 1] <- split_by_proportion(pars1$A0[, 1, 1], share)
    pars4$R0[, , 1] <- split_by_proportion(pars1$R0[, 1, 1], share)

    y1 <- simulate_deterministic(pars1, times)
    y4 <- simulate_deterministic(pars4, times)

    ## people are spread over the classes ...
    expect_true(all(apply(y4$prev_class, 2, max) > 0))
    ## ... but the totals by age group are unchanged
    expect_equal(apply(y4$U, c(1, 3), sum), apply(y1$U, c(1, 3), sum),
                 tolerance = tolerance)
    for (nm in infected_compartments) {
      expect_equal(apply(y4[[nm]], c(1, 3, 4), sum),
                   apply(y1[[nm]], c(1, 3, 4), sum), tolerance = tolerance)
    }
    same <- c("N", "prev_A", "prev_R", "infections_inc", "igas_inc",
              "gas_pharyngitis_inc", "scarlet_fever_inc",
              "gas_pharyngitis_inc_by_group", "scarlet_fever_inc_by_group",
              "daily_gas_pharyngitis_rate", "daily_scarlet_fever_rate",
              "scarlet_fever_cases", "births_inc")
    for (nm in same) {
      expect_equal(y4[[nm]], y1[[nm]], tolerance = tolerance)
    }
    expect_equal(y4$net_leavers_inc, y1$net_leavers_inc,
                 tolerance = tolerance_leavers)
    expect_true(all(y1$infections_inc[-1] > 0))
  }

  ## exactly, where nobody leaves or ages
  compare(1, closed_demography(1), 1e-10)
  compare(3, closed_demography(3), 1e-10)
  births_only <- closed_demography(3)
  births_only$alpha <- 7000
  compare(3, births_only, 1e-10)
  ## Those leaving and ageing are rounded to whole people in each class
  ## separately, so with them the totals differ by rounding: a few people
  ## in 100,000 after a year, and more in the weekly count of leavers,
  ## which is itself a sum of rounded numbers
  compare(1, demographic_parameters(1), 1e-4, 5e-3)
  compare(4, stable_demography(), 1e-4, 5e-3)
})

test_that("every completed infection moves a person up one class", {
  ## No transmission, so the only movements are of those infected at the
  ## start: 1,000 carriers in the first class, and 2,000 people incubating
  ## symptomatic infection in the second
  pars <- exposure_parameters(n_class = 4, beta = 0, p_F = 0.3)
  pars <- clear_initial(pars)
  pars$U0[1, ] <- c(100, 200, 300, 400)
  pars$A0[1, 1, 1] <- 1000
  pars$E0[1, 2, 1] <- 2000
  times <- seq(0, 3640, by = 7)

  check <- function(pars) {
    y <- simulate_unpacked(pars, times, n_particles = 5)
    n <- length(times)
    ## everybody has recovered, into the class above the one they were in
    expect_true(all(y$U[1, 1, , n] == 100))
    expect_true(all(y$U[1, 2, , n] == 200 + 1000))
    expect_true(all(y$U[1, 3, , n] == 300 + 2000))
    expect_true(all(y$U[1, 4, , n] == 400))
    for (nm in infected_compartments) {
      expect_true(all(y[[nm]][, , , , n] == 0))
    }
    ## nobody was infected, and each of those incubating was counted once
    ## as pharyngitis; those who went on to have scarlet fever were counted
    ## again as that
    expect_true(all(y$infections_inc == 0))
    expect_true(all(colSums(t(y$gas_pharyngitis_inc)) == 2000))
    expect_true(all(colSums(t(y$scarlet_fever_inc)) < 2000))
    expect_true(all(y$scarlet_fever_inc_by_group[1, , ] >= 0))
    expect_true(all(colSums(t(y$scarlet_fever_inc)) > 0))
    ## classes only ever gain people from the class below
    expect_true(all(apply(y$U[1, 1, , ], 1, diff) == 0))
    expect_true(all(apply(y$U[1, 2, , ], 1, diff) >= 0))
    expect_true(all(apply(y$U[1, 3, , ], 1, diff) >= 0))
    expect_true(all(apply(y$U[1, 4, , ], 1, diff) == 0))
    ## an infected person stays in the class that they were infected in
    expect_true(all(y$A[1, -1, , , ] == 0))
    expect_true(all(y$E[1, -2, , , ] == 0))
    expect_true(all(y$S[1, -2, , , ] == 0))
    expect_true(all(y$P[1, -2, , , ] == 0))
    expect_true(all(y$F[1, -2, , , ] == 0))
    y
  }

  ## with no period of complete immunity
  y <- check(pars)
  expect_true(all(y$R == 0))

  ## and with one, which everybody passes through, in the class that they
  ## were infected in, before moving up
  pars$delta_R <- 100
  pars$p_R <- 1
  y <- check(pars)
  expect_true(all(y$R[1, 3:4, , , ] == 0))
  expect_true(all(y$R[1, 1, 1, , 10] > 0))
  expect_true(all(y$R[1, 2, 1, , 10] > 0))
  expect_true(all(y$R[1, 1, 1, , ] <= 1000))
  expect_true(all(y$R[1, 2, 1, , ] <= 2000))

  ## carriers who do not gain complete immunity move up all the same
  pars$p_R <- 0
  y <- check(pars)
  expect_true(all(y$R[1, 1, , , ] == 0))
  expect_true(all(y$R[1, 2, 1, , 10] > 0))
})

test_that("the last class is absorbing", {
  pars <- exposure_parameters(n_class = 3)
  pars <- clear_initial(pars)
  pars$U0[1, 3] <- 9e5
  pars$A0[1, 3, 1] <- 1e5
  y <- simulate_unpacked(pars, seq(0, 728, by = 7), n_particles = 5)

  ## there is plenty of infection ...
  expect_true(all(y$infections_inc[, -1] > 0))
  ## ... but nobody leaves the last class, and nobody is lost
  expect_true(all(y$U[1, 1:2, , ] == 0))
  for (nm in infected_compartments) {
    expect_true(all(y[[nm]][1, 1:2, , , ] == 0))
  }
  expect_true(all(people_by_class(y)[1, 3, , ] == 1e6))
  expect_true(all(y$prev_class[1, 3, , ] == 1))
})

test_that("people are born into the first class", {
  ## 1,000 births a day, no deaths and no infection
  dem_pars <- closed_demography(1)
  dem_pars$alpha <- 7000
  pars <- exposure_parameters(n_class = 3, beta = 0, prev_A = 0,
                              demographic_pars = dem_pars)
  pars <- clear_initial(pars)
  pars$U0[1, 3] <- 1e6
  y <- simulate_unpacked(pars, seq(0, 70, by = 7), n_particles = 3)

  expect_true(all(t(y$U[1, 1, , ]) == seq(0, 70, by = 7) * 1000))
  expect_true(all(y$U[1, 2, , ] == 0))
  expect_true(all(y$U[1, 3, , ] == 1e6))
  expect_true(all(y$births_inc[, -1] == 7000))
})

test_that("people keep their class as they age", {
  dem_pars <- closed_demography(3)
  dem_pars$r_age <- 1 / 52
  ## no transmission, and carriage that does not end
  pars <- exposure_parameters(n_group = 3, n_class = 3, beta = 0,
                              delta_A = 1e12, demographic_pars = dem_pars)
  pars <- clear_initial(pars)
  ## everybody starts in the youngest group: uninfected in the second
  ## class, carriers in the third
  pars$U0[1, 2] <- 1e6
  pars$A0[1, 3, 1] <- 1e5
  times <- seq(0, 364, by = 28)
  y <- simulate_unpacked(pars, times, n_particles = 3)
  n <- length(times)

  ## they reach the older groups ...
  expect_true(all(y$U[2:3, 2, , n] > 0))
  expect_true(all(y$A[2:3, 3, 1, , n] > 0))
  expect_true(all(y$U[1, 2, , n] < 1e6))
  ## ... in the class and compartment they started in
  expect_true(all(y$U[, c(1, 3), , ] == 0))
  expect_true(all(y$A[, 1:2, , , ] == 0))
  for (nm in setdiff(infected_compartments, "A")) {
    expect_true(all(y[[nm]] == 0))
  }
  ## ageing is deterministic, and loses nobody (but for rounding, of up to
  ## one person per group and day)
  expect_equal(y$U[, , 1, ], y$U[, , 2, ])
  expect_equal(apply(y$U[, 2, , ], 2:3, sum), array(1e6, c(3, n)),
               tolerance = 1e-3)
  expect_equal(apply(y$A[, 3, 1, , ], 2:3, sum), array(1e5, c(3, n)),
               tolerance = 1e-2)
  ## the share of each group in each class is reported a step later
  expect_equal(y$prev_class[1, 2, , 1], rep(1e6 / 1.1e6, 3))
  expect_equal(y$prev_class[1, 3, , 1], rep(1e5 / 1.1e6, 3))
})

test_that("the population by class adds up", {
  ## transmission, both kinds of immunity, births, deaths and ageing
  dem_pars <- stable_demography()
  gas_pars <- example_gas_parameters(4)
  gas_pars$n_class <- 3
  gas_pars$eta_U <- 0.7
  gas_pars$eta_S <- 0.5
  pars <- model_parameters(gas_pars, demographic_pars = dem_pars)
  times <- 0:60
  y <- simulate_unpacked(pars, times, n_particles = 4)
  n <- length(times)

  for (nm in c("U", infected_compartments)) {
    expect_true(all(y[[nm]] >= 0))
    expect_true(all(y[[nm]] == round(y[[nm]])))
  }
  ## every class and compartment is occupied at some point
  expect_true(all(apply(y$U, 2, max) > 0))
  for (nm in infected_compartments) {
    expect_true(all(apply(y[[nm]], 2:3, max) > 0))
  }

  ## the classes add up to the population of each age group
  by_class <- people_by_class(y)
  expect_equal(apply(by_class, c(1, 3, 4), sum), y$N)
  ## and the reported shares are those of the previous step
  expect_equal(apply(y$prev_class, c(1, 3, 4), sum), array(1, dim(y$N)))
  share <- by_class / rep(y$N, each = 1)[rep(seq_len(4), 3) +
                                           rep(4 * (seq_len(4 * n) - 1),
                                               each = 12)]
  expect_equal(y$prev_class[, , , -1], share[, , , -n])
  ## prevalences are shares of the whole age group
  expect_equal(y$prev_A[, , -1],
               (apply(y$A, c(1, 4, 5), sum) / y$N)[, , -n])
  expect_equal(y$prev_R[, , -1],
               (apply(y$R, c(1, 4, 5), sum) / y$N)[, , -n])
})

test_that("complete immunity is optional", {
  pars <- exposure_parameters(n_class = 3, p_R = 1, eta_U = 0.5)
  times <- seq(0, 364, by = 7)

  ## with no duration, nobody ever has complete immunity
  expect_equal(pars$delta_R, 0)
  y <- simulate_unpacked(pars, times, n_particles = 3)
  expect_true(all(y$infections_inc[, -1] > 0))
  expect_true(all(y$R == 0))
  expect_true(all(y$prev_R == 0))

  ## with a duration, those recovering do
  pars$delta_R <- 50
  y <- simulate_unpacked(pars, times, n_particles = 3)
  expect_true(all(apply(y$R, 4:5, sum)[, -1] > 0))
  expect_true(all(y$prev_R[, , -(1:2)] > 0))

  ## anybody who starts with complete immunity that has no duration loses
  ## it at the first step, moving up a class as if recovering
  pars <- exposure_parameters(n_class = 3, beta = 0, prev_A = 0)
  pars <- clear_initial(pars)
  pars$U0[1, ] <- c(10, 20, 30)
  pars$R0[1, , 1] <- c(1000, 2000, 3000)
  y <- simulate_unpacked(pars, 0:2, n_particles = 3)
  expect_true(all(y$R[1, , 1, , 1] == c(1000, 2000, 3000)))
  expect_true(all(y$R[, , , , -1] == 0))
  expect_true(all(y$U[1, , , 2] == c(10, 20 + 1000, 30 + 2000 + 3000)))
  expect_true(all(y$U[1, , , 3] == c(10, 20 + 1000, 30 + 2000 + 3000)))
})

test_that("the deterministic model is the mean of the stochastic model", {
  pars <- exposure_parameters(n_group = 2, n_class = 3, eta_U = 0.6,
                              eta_S = 0.5,
                              demographic_pars = demographic_parameters(2))
  times <- seq(0, 56, by = 7)
  det <- simulate_deterministic(pars, times)
  expect_identical(simulate_deterministic(pars, times), det)

  sys <- dust2::dust_system_create(model, pars, n_particles = 300, seed = 1L,
                                   n_threads = 2)
  dust2::dust_system_set_state_initial(sys)
  y <- dust2::dust_unpack_state(sys, dust2::dust_system_simulate(sys, times))

  expect_equal(apply(y$U, c(1, 2, 4), mean), det$U, tolerance = 1e-3)
  expect_equal(apply(y$A, c(1, 2, 3, 5), mean), det$A, tolerance = 1e-2)
  expect_equal(apply(y$prev_class, c(1, 2, 4), mean), det$prev_class,
               tolerance = 1e-3)
  expect_equal(colMeans(y$infections_inc), det$infections_inc,
               tolerance = 1e-2)
  expect_equal(colMeans(y$gas_pharyngitis_inc), det$gas_pharyngitis_inc,
               tolerance = 1e-2)
  ## particles differ
  expect_false(all(y$U[, , 1, ] == y$U[, , 2, ]))
})

test_that("the age-structured model runs for years with classes", {
  transform <- helium_create_transform(NULL)
  gas_pars <- example_helium_parameters()
  gas_pars$n_class <- 4
  gas_pars$eta_U <- 0.8
  gas_pars$eta_S <- 0.6
  pars <- transform(gas_pars)
  pars$r_age[] <- 1 / (5 * 52)
  times <- seq(0, 3 * 364, by = 28)
  y <- simulate_unpacked(pars, times, n_particles = 2)

  for (nm in names(y)) {
    expect_true(all(is.finite(y[[nm]])), label = nm)
    expect_true(all(y[[nm]] >= 0), label = nm)
  }
  expect_equal(apply(people_by_class(y), c(1, 3, 4), sum), y$N)
  expect_true(all(y$daily_gas_pharyngitis_rate_00[, -1] > 0))
  expect_true(all(y$daily_gas_pharyngitis_rate_01_04[, -1] > 0))
  expect_true(all(y$daily_gas_pharyngitis_rate_75[, -1] > 0))
  expect_true(all(y$igas_inc[, -1] > 0))
})

## ---------------------------------------------------------------------------
## 2. Effect of the classes

test_that("infection and symptoms follow the class exactly", {
  ## Two age groups that mix unevenly, three classes that differ in
  ## susceptibility and symptoms, and different numbers in every group and
  ## class. The first two steps of the deterministic model are worked out
  ## here independently.
  dem_pars <- closed_demography(2)
  dem_pars$gamma <- matrix(c(1.4, 0.5, 0.5, 1.6), 2, 2) / 1375000
  pars <- exposure_parameters(n_group = 2, n_class = 3, beta = 2,
                              theta_A = 0.5, p_S = 0.6, delta_A = 30,
                              demographic_pars = dem_pars)
  s <- c(1, 0.6, 0.2)
  symptoms <- c(1, 0.5, 0.25)
  pars$rel_susceptibility <- s
  pars$p_symptoms <- 0.6 * matrix(symptoms, 2, 3, byrow = TRUE)
  pars <- clear_initial(pars)
  u0 <- matrix(c(3e5, 4e5, 2e5, 1e5, 1e5, 2e5), 2, 3)
  a0 <- matrix(c(1e4, 5e3, 2e4, 0, 3e4, 1e4), 2, 3)
  pars$U0[] <- u0
  pars$A0[, , 1] <- a0
  n <- rowSums(u0) + rowSums(a0)

  y <- simulate_deterministic(pars, 0:2)

  ## those returning to the uninfected move up a class, except from the last
  move_up <- function(x) {
    cbind(0, x[, 1], x[, 2] + x[, 3])
  }
  clear <- 1 - exp(-1 / pars$delta_A)

  ## Step 1: the transmission rate is not yet set, so nobody is infected,
  ## but carriers begin to clear
  a1 <- a0 * (1 - clear)
  u1 <- u0 + move_up(a0 * clear)
  expect_equal(y$A[, , 1, 2], a1, tolerance = 1e-12)
  expect_equal(y$U[, , 2], u1, tolerance = 1e-12)
  expect_equal(y$infections_inc[[2]], 0)
  expect_true(all(y$E[, , , 2] == 0))

  ## Step 2: the force of infection on each age group, from carriers only
  foi <- pars$beta *
    drop(dem_pars$gamma %*% (pars$theta_A * rowSums(a1)))
  infected <- u1 * (1 - exp(-outer(foi, s) / 7))
  symptomatic <- infected * rep(0.6 * symptoms, each = 2)
  expect_equal(y$E[, , 1, 3], symptomatic, tolerance = 1e-12)
  expect_equal(y$A[, , 1, 3], a1 * (1 - clear) + infected - symptomatic,
               tolerance = 1e-12)
  expect_equal(y$U[, , 3], u1 - infected + move_up(a1 * clear),
               tolerance = 1e-12)
  expect_equal(y$infections_inc[[3]], sum(infected), tolerance = 1e-12)
  ## iGAS does not depend on the class
  expect_equal(y$igas_inc[[3]], sum(n * (1 - exp(-foi * pars$p_I / 7))),
               tolerance = 1e-12)
  ## every class and group differs, so the check is of each one
  expect_equal(length(unique(c(symptomatic))), 6)
})

test_that("a class that is not susceptible is never infected", {
  pars <- exposure_parameters(n_class = 2)
  pars$rel_susceptibility <- c(1, 0)
  pars <- clear_initial(pars)
  pars$U0[1, 2] <- 9e5
  pars$A0[1, 1, 1] <- 1e5
  y <- simulate_unpacked(pars, seq(0, 364, by = 7), n_particles = 3)

  expect_true(all(y$infections_inc == 0))
  expect_true(all(y$E == 0))
  expect_true(all(y$gas_pharyngitis_inc == 0))
  ## iGAS does not depend on the class
  expect_true(all(y$igas_inc[, 2] > 0))

  ## while the same people in a susceptible class are infected
  pars$rel_susceptibility <- c(1, 0.5)
  y <- simulate_unpacked(pars, seq(0, 364, by = 7), n_particles = 3)
  expect_true(all(y$infections_inc[, -1] > 0))
})

test_that("a class that has no symptoms only carries", {
  pars <- exposure_parameters(n_class = 2, p_S = 1)
  pars$p_symptoms[1, ] <- c(1, 0)
  pars <- clear_initial(pars)
  pars$U0[1, 2] <- 9e5
  pars$A0[1, 2, 1] <- 1e5
  y <- simulate_unpacked(pars, seq(0, 364, by = 7), n_particles = 3)

  expect_true(all(y$infections_inc[, -1] > 0))
  for (nm in c("E", "S", "P", "F")) {
    expect_true(all(y[[nm]] == 0))
  }
  expect_true(all(y$gas_pharyngitis_inc == 0))
  expect_true(all(y$scarlet_fever_inc == 0))

  ## while in the first class every infection is symptomatic
  pars <- clear_initial(pars)
  pars$U0[1, 1] <- 9e5
  pars$A0[1, 2, 1] <- 1e5
  y <- simulate_unpacked(pars, c(0, 7, 14), n_particles = 3)
  expect_true(all(y$E[1, 1, 1, , -1] > 0))
  expect_true(all(y$A[1, 1, 1, , ] == 0))
})

test_that("immunity reduces infection and symptoms", {
  ## from the same starting position, over a year
  simulate <- function(eta_U, eta_S) {
    pars <- exposure_parameters(n_class = 3, beta = 1,
                                demographic_pars = demographic_parameters(1))
    pars$rel_susceptibility <- eta_U^(0:2)
    pars$p_symptoms[1, ] <- pars$p_S * eta_S^(0:2)
    pars <- clear_initial(pars)
    pars$U0[1, ] <- c(2e7, 2e7, 1.5e7)
    pars$A0[1, 1, 1] <- 1e6
    y <- simulate_deterministic(pars, seq(0, 364, by = 7))
    infections <- sum(y$infections_inc)
    c(infections = infections,
      symptomatic = sum(y$gas_pharyngitis_inc) / infections)
  }
  none <- simulate(1, 1)
  susceptibility <- simulate(0.5, 1)
  symptoms <- simulate(1, 0.5)
  both <- simulate(0.5, 0.5)

  ## immunity against infection means fewer infections
  expect_lt(susceptibility[["infections"]], none[["infections"]])
  expect_lt(both[["infections"]], symptoms[["infections"]])
  ## immunity against symptoms means that fewer of them are symptomatic.
  ## (It need not mean fewer symptomatic infections in all: carriers are
  ## infectious for longer than those with symptoms, so that it can
  ## increase transmission.)
  expect_lt(symptoms[["symptomatic"]], none[["symptomatic"]])
  expect_lt(both[["symptomatic"]], susceptibility[["symptomatic"]])
  ## without it, the share is the probability of symptoms, less the few
  ## who go on to scarlet fever or are still incubating
  expect_equal(none[["symptomatic"]], 0.6, tolerance = 0.01)
})

test_that("partial immunity concentrates disease in the young", {
  ## Four age groups that mix evenly, run until the model settles. Without
  ## immunity every age group has the same rate of pharyngitis. With
  ## immunity that builds with exposure the rate falls with age, but adults
  ## still have some.
  rate_by_age <- function(...) {
    pars <- exposure_parameters(n_group = 4, n_class = 4, beta = 1,
                                p_S = 0.4, delta_A = 60, theta_A = 0.5, ...,
                                demographic_pars = stable_demography())
    y <- simulate_deterministic(pars, c(290, 300) * 364)
    ## the model has settled
    expect_equal(y$prev_class[, , 2], y$prev_class[, , 1], tolerance = 1e-6)
    list(rate = y$gas_pharyngitis_inc_by_group[, 2] / y$N[, 2],
         class = y$prev_class[, , 2])
  }

  none <- rate_by_age()
  expect_equal(none$rate, rep(none$rate[[1]], 4), tolerance = 1e-3)
  expect_true(all(none$rate > 0))

  immune <- rate_by_age(eta_U = 0.7, eta_S = 0.5)
  expect_true(all(diff(immune$rate) < 0))
  expect_gt(immune$rate[[4]], 0)
  expect_gt(immune$rate[[4]], immune$rate[[1]] / 20)
  expect_lt(immune$rate[[4]], immune$rate[[1]] * 0.9)
  ## older age groups have had more infections: the share that has had at
  ## least k rises with age, for every k (or is the same to rounding, where
  ## everyone has)
  at_least <- t(apply(immune$class[, 4:1], 1, cumsum))[, 3:1]
  expect_true(all(apply(at_least, 2, diff) > -1e-12))
  expect_true(all(diff(at_least[1:2, ]) > 0))
})

## ---------------------------------------------------------------------------
## 3. Parameters and initial conditions

test_that("exposure_effect", {
  expect_equal(exposure_effect(0.5, 1), 1)
  expect_equal(exposure_effect(0.5, 4), c(1, 0.5, 0.25, 0.125))
  expect_equal(exposure_effect(1, 3), c(1, 1, 1))
  expect_equal(exposure_effect(0, 3), c(1, 0, 0))
  expect_error(exposure_effect(1.1, 3), "'eta' must be between 0 and 1")
  expect_error(exposure_effect(-0.1, 3), "'eta' must be between 0 and 1")
  expect_error(exposure_effect(c(0.1, 0.2), 3), "'eta' must be of length 1")
})

test_that("model_parameters describes immunity", {
  gas_pars <- exposure_gas_parameters(n_class = 3)

  ## no effect unless given: the probabilities of symptoms and of scarlet
  ## fever are those given, in every class
  p_s <- gas_pars$p_S
  p_f <- gas_pars$p_F
  by_class <- function(x) matrix(x, 1, 3)
  pars <- model_parameters(gas_pars)
  expect_equal(pars$rel_susceptibility, c(1, 1, 1))
  expect_equal(pars$p_symptoms, by_class(p_s))
  expect_equal(pars$p_scarlet_fever, by_class(p_f))

  ## each infection multiplies susceptibility and symptoms
  gas_pars$eta_U <- 0.5
  gas_pars$eta_S <- 0.1
  pars <- model_parameters(gas_pars)
  expect_equal(pars$rel_susceptibility, c(1, 0.5, 0.25))
  expect_equal(pars$p_symptoms, by_class(p_s * c(1, 0.1, 0.01)))
  expect_equal(pars$p_scarlet_fever, by_class(p_f))
  gas_pars$eta_F <- 0.2
  expect_equal(model_parameters(gas_pars)$p_scarlet_fever,
               by_class(p_f * c(1, 0.2, 0.04)))
  gas_pars$rel_scarlet_fever <- c(1, 0.7, 0)
  expect_equal(model_parameters(gas_pars)$p_scarlet_fever,
               by_class(p_f * c(1, 0.7, 0)))
  expect_equal(pars$eta_U, 0.5)
  expect_equal(pars$eta_S, 0.1)

  ## or the effect of each class can be given
  gas_pars$rel_susceptibility <- c(1, 0.9, 0.3)
  gas_pars$rel_symptoms <- c(1, 0.2, 0.2)
  pars <- model_parameters(gas_pars)
  expect_equal(pars$rel_susceptibility, c(1, 0.9, 0.3))
  expect_equal(pars$p_symptoms, by_class(p_s * c(1, 0.2, 0.2)))

  ## the effects that the probabilities were made from are not passed on
  expect_false(any(c("rel_symptoms", "rel_scarlet_fever",
                     "rel_scarlet_fever_age") %in% names(pars)))

  ## or the probabilities themselves, which are then used as they are
  gas_pars$p_symptoms <- by_class(c(0.9, 0.5, 0.1))
  gas_pars$p_scarlet_fever <- by_class(c(0.3, 0.2, 0.1))
  pars <- model_parameters(gas_pars)
  expect_equal(pars$p_symptoms, by_class(c(0.9, 0.5, 0.1)))
  expect_equal(pars$p_scarlet_fever, by_class(c(0.3, 0.2, 0.1)))

  ## the number of classes is passed on as it was given
  gas_pars <- exposure_gas_parameters(n_class = 3L)
  expect_identical(model_parameters(gas_pars)$n_class, 3L)

  ## complete immunity is off unless asked for
  gas_pars <- example_gas_parameters()
  gas_pars$delta_R <- gas_pars$p_R <- gas_pars$prev_R <- NULL
  pars <- model_parameters(gas_pars)
  expect_equal(pars$delta_R, 0)
  expect_equal(pars$p_R, 0)
  expect_equal(pars$prev_R, 0)
  expect_true(all(pars$R0 == 0))
  y <- model_simulate(pars, c(0, 7, 14), n_particles = 2, seed = 1L)
  expect_true(all(y["R", , ] == 0))
  expect_true(all(y["infections_inc", , -1] > 0))
})

test_that("check_gas_parameters checks immunity", {
  pars <- exposure_parameters(n_group = 2, n_class = 3, eta_U = 0.5)
  expect_silent(check_gas_parameters(pars, 2))

  check <- function(..., error) {
    expect_error(check_gas_parameters(modifyList(pars, list(...)), 2), error)
  }
  check(n_class = 0, error = "'n_class' must be greater than 0")
  check(n_class = 2.5, error = "'n_class' must be an integer")
  check(rel_susceptibility = c(1, 0.5),
        error = "'rel_susceptibility' must be of length 3")
  check(rel_susceptibility = c(1, -0.5, 0.2),
        error = "'rel_susceptibility' must be greater than or equal to 0")
  check(p_symptoms = pars$p_symptoms[, 1:2],
        error = "'p_symptoms' must be of dimension 2, 3")
  ## the probability of symptoms cannot exceed 1 in any age group or class
  check(p_symptoms = replace(pars$p_symptoms, 4, 1.5),
        error = "'p_symptoms' must be between 0 and 1")
  check(p_scarlet_fever = t(pars$p_scarlet_fever),
        error = "'p_scarlet_fever' must be of dimension 2, 3")
  check(p_scarlet_fever = replace(pars$p_scarlet_fever, 4, -0.5),
        error = "'p_scarlet_fever' must be between 0 and 1")
  check(delta_R = -1, error = "'delta_R' must be greater than or equal to 0")
  check(U0 = pars$U0[, 1:2], error = "'U0' must be of length 6")
  check(U0 = t(pars$U0), error = "'U0' must be of dimension 2, 3")
  check(A0 = pars$A0[, 1, , drop = FALSE], error = "'A0' must be of length 6")
  check(S0 = aperm(pars$S0, c(2, 1, 3)),
        error = "'S0' must be of dimension 2, 3, 2")
  check(U0 = pars$U0 - 1e9,
        error = "'U0' must be greater than or equal to 0")
  check(R0 = pars$R0 + 0.5, error = "'R0' must be an integer")

  ## a relative susceptibility above 1 is allowed, as is a model with a
  ## period of complete immunity
  expect_silent(check_gas_parameters(
    modifyList(pars, list(rel_susceptibility = c(1, 2, 3), delta_R = 10)),
    2))
  ## parameters with no classes are those of a single class
  pars1 <- example_parameters()
  pars1$n_class <- NULL
  expect_silent(check_gas_parameters(pars1))
})

test_that("split_by_proportion", {
  ## whole numbers are kept
  p <- rbind(c(0.5, 0.25, 0.25), c(0, 1, 0))
  expect_equal(split_by_proportion(c(100, 7), p),
               rbind(c(50, 25, 25), c(0, 7, 0)))
  ## nothing to share out
  expect_equal(split_by_proportion(c(0, 0), p), matrix(0, 2, 3))
  ## a single class takes everything
  expect_equal(split_by_proportion(c(3, 11), matrix(1, 2, 1)),
               matrix(c(3, 11)))
  ## remainders go to the classes that lost most by rounding down
  expect_equal(split_by_proportion(10, rbind(c(0.26, 0.37, 0.37))),
               rbind(c(2, 4, 4)))
  expect_equal(split_by_proportion(10, rbind(c(0.39, 0.33, 0.28))),
               rbind(c(4, 3, 3)))
  ## and to the first, where they are tied
  expect_equal(split_by_proportion(1, rbind(c(1, 1, 1) / 3)),
               rbind(c(1, 0, 0)))
  expect_equal(split_by_proportion(2, rbind(c(1, 1, 1) / 3)),
               rbind(c(1, 1, 0)))

  ## in general: whole, not negative, the right total, and within one
  ## person of the exact share
  set.seed(1)
  n <- c(0, 1, 2, 17, 1234567, 56e6)
  p <- matrix(rexp(6 * 5), 6, 5)
  p <- p / rowSums(p)
  x <- split_by_proportion(n, p)
  expect_equal(dim(x), c(6, 5))
  expect_equal(rowSums(x), n)
  expect_true(all(x >= 0))
  expect_true(all(x == round(x)))
  expect_true(all(abs(x - n * p) < 1))
})

test_that("exposure_stationary", {
  arrivals <- c(1, 0, 0, 0)
  none <- rep(0, 4)

  ## with no infection, people stay as they arrive
  expect_equal(exposure_stationary(arrivals, 0.1, none, none), arrivals)
  expect_equal(exposure_stationary(c(0.2, 0.3, 0.1, 0.4), 0.1, none, none),
               c(0.2, 0.3, 0.1, 0.4))
  expect_equal(exposure_stationary(c(0.2, 0.3, 0.1, 0.4), 0, none, none),
               c(0.2, 0.3, 0.1, 0.4))

  ## with the same rate of infection in every class, and no time spent
  ## infected, the number of infections that a person has had by the time
  ## they leave is geometric
  turnover <- 0.02
  infection <- 0.06
  p <- exposure_stationary(arrivals, turnover, rep(infection, 4), none)
  x <- infection / (turnover + infection)
  expect_equal(p, c((1 - x) * x^(0:2), x^3))
  expect_equal(sum(p), 1)

  ## time spent infected slows the progression
  episode <- 5
  p_slow <- exposure_stationary(arrivals, turnover, rep(infection, 4),
                                rep(episode, 4))
  x <- 1 / (1 / infection + episode)
  x <- x / (turnover + x)
  expect_equal(p_slow, c((1 - x) * x^(0:2), x^3))
  expect_gt(p_slow[[1]], p[[1]])
  expect_lt(p_slow[[4]], p[[4]])

  ## nobody passes a class that cannot be infected
  p <- exposure_stationary(arrivals, turnover, c(0.06, 0.06, 0, 0.06), none)
  expect_equal(p[[4]], 0)
  expect_equal(sum(p), 1)
  expect_gt(p[[3]], 0)
  ## those arriving above it carry on
  p <- exposure_stationary(c(0.5, 0, 0, 0.5), turnover,
                           c(0.06, 0.06, 0, 0.06), none)
  expect_equal(p[[4]], 0.5)

  ## if nobody leaves, everybody ends in the first class they cannot leave
  expect_equal(exposure_stationary(arrivals, 0, rep(0.06, 4), none),
               c(0, 0, 0, 1))
  expect_equal(exposure_stationary(c(0.4, 0.1, 0.3, 0.2), 0,
                                   c(0.06, 0, 0.06, 0.06), none),
               c(0, 0.5, 0, 0.5))
  ## a single class holds everybody
  expect_equal(exposure_stationary(1, 0.1, 0.06, 0), 1)

  ## in general, it is the stationary distribution of the process
  set.seed(1)
  for (i in 1:5) {
    arrivals <- rexp(4)
    arrivals <- arrivals / sum(arrivals)
    turnover <- rexp(1, 20)
    infection <- rexp(4, 10)
    episode <- rexp(4, 0.2)
    p <- exposure_stationary(arrivals, turnover, infection, episode)
    progression <- c(1 / (1 / infection[1:3] + episode[1:3]), 0)
    ## arrivals and those moving up from below balance those leaving
    gain <- turnover * arrivals + c(0, (progression * p)[1:3])
    expect_equal(gain, (turnover + progression) * p)
    expect_equal(sum(p), 1)
  }
})

test_that("initial_exposure is a distribution over the classes", {
  ## one class
  expect_equal(initial_exposure(example_parameters(3)), matrix(1, 3, 1))

  pars <- exposure_parameters(n_group = 4, n_class = 3, eta_U = 0.6,
                              eta_S = 0.5, beta = 0.3,
                              demographic_pars = stable_demography())
  p <- initial_exposure(pars)
  expect_equal(dim(p), c(4, 3))
  expect_true(all(p > 0))
  expect_equal(rowSums(p), rep(1, 4))
  expect_identical(initial_exposure(pars), p)

  ## older groups have had more infections
  at_least <- t(apply(p[, 3:1], 1, cumsum))[, 2:1]
  expect_true(all(apply(at_least, 2, diff) > 0))

  ## `at_least` has a column for those who have had at least one infection,
  ## and one for those who have had at least two
  exposed <- function(...) {
    args <- modifyList(list(n_group = 4, n_class = 3, eta_U = 0.6,
                            eta_S = 0.5, beta = 0.3,
                            demographic_pars = stable_demography()),
                       list(...))
    p <- initial_exposure(do.call(exposure_parameters, args))
    t(apply(p[, 3:1], 1, cumsum))[, 2:1]
  }
  expect_equal(exposed(), at_least)

  ## more transmission means more infections
  expect_true(all(exposed(beta = 0.6) > at_least))
  expect_true(all(exposed(prev_A = rep(0.2, 4)) > at_least))
  expect_true(all(exposed(theta_A = 1, prev_A = rep(0.1001, 4)) > at_least))
  ## a higher probability of symptoms means more symptomatic infection for
  ## the same carriage, and less time spent infected
  expect_true(all(exposed(p_S = 0.8) > at_least))
  ## less immunity against infection means more second infections
  expect_true(all(exposed(eta_U = 0.9)[, 2] > at_least[, 2]))

  ## less transmission means fewer, as does being infected (or immune) for
  ## longer
  expect_true(all(exposed(beta = 0.1) < at_least))
  expect_true(all(exposed(delta_R = 5000, p_R = 1) < at_least))
})

test_that("initial_exposure with no transmission is all in the first class", {
  first <- cbind(rep(1, 4), 0, 0)
  expect_first <- function(...) {
    pars <- exposure_parameters(n_group = 4, n_class = 3, eta_U = 0.6, ...,
                                demographic_pars = stable_demography())
    expect_equal(initial_exposure(pars), first)
  }
  expect_first(beta = 0)
  expect_first(prev_A = rep(0, 4))
  ## carriers who are not infectious, and nobody with symptoms
  expect_first(theta_A = 0, p_S = 0)

  ## where nobody can be infected twice, nobody is in the third class
  pars <- exposure_parameters(n_group = 4, n_class = 3, eta_U = 0,
                              demographic_pars = stable_demography())
  p <- initial_exposure(pars)
  expect_equal(p[, 3], rep(0, 4))
  expect_true(all(p[, 1:2] > 0))
})

test_that("initial_exposure copes with extremes", {
  ## every infection symptomatic: carriage implies unlimited transmission,
  ## so that everybody has been infected as often as can be counted, as
  ## fast as infections can follow one another
  pars <- exposure_parameters(n_class = 3, p_S = 1,
                              demographic_pars = demographic_parameters(1))
  p <- initial_exposure(pars)
  expect_true(all(is.finite(p)))
  expect_equal(sum(p), 1)
  expect_gt(p[[3]], 0.99)

  ## an age group with nobody in it
  dem_pars <- stable_demography()
  dem_pars$N0[[3]] <- 0
  pars <- exposure_parameters(n_group = 4, n_class = 3, eta_U = 0.6,
                              beta = 0.3, demographic_pars = dem_pars)
  p <- initial_exposure(pars)
  expect_true(all(is.finite(p)))
  expect_equal(rowSums(p), rep(1, 4))

  ## no ageing: only the youngest group is replenished, and the others
  ## have been infected as often as they can be
  pars <- exposure_parameters(n_group = 3, n_class = 3, eta_U = 0.6,
                              demographic_pars = demographic_parameters(3))
  p <- initial_exposure(pars)
  expect_true(all(p[1, ] > 0))
  expect_equal(p[2:3, ], rbind(c(0, 0, 1), c(0, 0, 1)))

  ## births given as a series over time: the first value is used
  pars1 <- exposure_parameters(n_class = 3, eta_U = 0.6, beta = 0.3,
                               demographic_pars = demographic_parameters(1))
  pars2 <- pars1
  pars2$alpha <- c(pars1$alpha, 1, 2, 3)
  expect_identical(initial_exposure(pars2), initial_exposure(pars1))
})

test_that("initial_exposure solves its equations", {
  ## The distribution is the fixed point of: distribution -> share of
  ## infections that are symptomatic -> symptomatic prevalence -> force of
  ## infection -> distribution. Follow that round here, independently, and
  ## check that we come back to where we started.
  dem_pars <- stable_demography()
  dem_pars$gamma <- matrix(c(4, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
                           4, 4) / sum(dem_pars$N0)
  check <- function(...) {
    pars <- exposure_parameters(n_group = 4, n_class = 4, ...,
                                demographic_pars = dem_pars)
    p <- initial_exposure(pars)
    s <- pars$rel_susceptibility
    ## (the same in every age group)
    q <- pars$p_symptoms[1, ]
    p_f <- pars$p_scarlet_fever[1, ]
    ## for each infection in a class: days of infectious symptoms (as
    ## pharyngitis, or before the rash of scarlet fever), and the chance
    ## of carriage
    infectious <- q * ((1 - p_f) * pars$delta_S + p_f * pars$delta_P)
    carrier <- 1 - q
    ## so, by age group, days of infectious symptoms for each day of
    ## carriage
    ratio <- drop(p %*% (s * infectious)) / drop(p %*% (s * carrier)) /
      pars$delta_A
    prevalence <- pars$prev_A * (pars$theta_A + ratio)
    foi <- pars$beta * drop(pars$gamma %*% (prevalence * pars$N0))

    ## time from infection to being uninfected again, in weeks
    episode <- (q * (pars$delta_E + (1 - p_f) * pars$delta_S +
                       p_f * (pars$delta_P + pars$delta_F) +
                       pars$delta_R) +
                  (1 - q) * (pars$delta_A + pars$p_R * pars$delta_R)) / 7
    turnover <- c(pars$alpha, pars$r_age[-4] * pars$N0[-4]) / pars$N0
    arrivals <- rbind(c(1, 0, 0, 0), p[-4, ])
    for (i in 1:4) {
      progression <- c(1 / (1 / (foi[[i]] * s[-4]) + episode[-4]), 0)
      gain <- turnover[[i]] * arrivals[i, ] + c(0, (progression * p[i, ])[-4])
      expect_equal(gain, (turnover[[i]] + progression) * p[i, ],
                   tolerance = 1e-9)
    }
    p
  }
  p <- check(beta = 0.3, eta_U = 0.7, eta_S = 0.5, p_S = 0.4, delta_A = 60,
             theta_A = 0.5, prev_A = rep(0.005, 4))
  ## the population is spread over the classes, so the check has force
  expect_true(all(p > 0.01))
  expect_true(all(p < 0.9))
  ## with complete immunity as well
  check(beta = 0.3, eta_U = 0.7, eta_S = 0.5, p_S = 0.4, delta_A = 60,
        theta_A = 0.5, prev_A = rep(0.005, 4), delta_R = 200, p_R = 0.5)
  ## and with stronger feedback from symptoms to transmission
  check(beta = 0.2, eta_U = 0.9, eta_S = 0.1, p_S = 0.9, delta_A = 20,
        theta_A = 0.1)
  ## and where scarlet fever is common in the first infection only, with
  ## a long time before its rash
  p_all <- check(beta = 0.3, eta_U = 0.7, eta_S = 0.5, p_S = 0.4,
                 delta_A = 60, theta_A = 0.5, prev_A = rep(0.005, 4),
                 p_F = 0.9, delta_P = 30)
  p_first <- check(beta = 0.3, eta_U = 0.7, eta_S = 0.5, p_S = 0.4,
                   delta_A = 60, theta_A = 0.5, prev_A = rep(0.005, 4),
                   p_F = 0.9, delta_P = 30, eta_F = 0.1)
  expect_false(isTRUE(all.equal(p_first, p_all)))
})

test_that("initial_exposure is close to the equilibrium of the model", {
  ## Run the model until it settles, then ask for the initial distribution
  ## given the prevalence of carriage that it settled at. The two differ in
  ## that the calculation treats the time spent infected as exponentially
  ## distributed.
  check <- function(dem_pars, ..., years = 1000) {
    n_group <- length(dem_pars$N0)
    gas_pars <- exposure_gas_parameters(n_group, n_class = 4, ...)
    pars <- model_parameters(gas_pars, demographic_pars = dem_pars)
    y <- simulate_deterministic(pars, c(years - 20, years) * 364)

    ## the model has settled, with infection present
    settled <- matrix(y$prev_class[, , 2], n_group)
    expect_equal(settled, matrix(y$prev_class[, , 1], n_group),
                 tolerance = 1e-4)
    expect_true(all(y$prev_A[, 2] > 0.001))

    gas_pars$prev_A <- y$prev_A[, 2]
    dem_pars$N0 <- round(y$N[, 2])
    p <- initial_exposure(model_parameters(gas_pars,
                                           demographic_pars = dem_pars))
    ## to within one person in a hundred, in every age group and class
    expect_lt(max(abs(p - settled)), 0.01)
    p
  }
  dem_pars <- stable_demography()
  dem_pars$gamma <- matrix(c(4, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
                           4, 4) / sum(dem_pars$N0)

  p <- check(dem_pars, beta = 0.3, p_S = 0.4, delta_A = 60, theta_A = 0.5,
             eta_U = 0.7, eta_S = 0.5)
  ## the population is spread over the classes, so the check has force
  expect_true(all(p > 0.05))
  expect_true(all(p < 0.6))

  ## with a period of complete immunity
  check(dem_pars, beta = 1, p_S = 0.4, delta_A = 60, theta_A = 0.5,
        eta_U = 0.7, eta_S = 0.5, delta_R = 100, p_R = 0.3)
  ## and for a single group
  check(demographic_parameters(1), beta = 1, p_S = 0.4, delta_A = 150,
        theta_A = 0.5, eta_U = 0.3, eta_S = 0.2)
  ## with scarlet fever that is common, slow, and mostly a first infection
  check(dem_pars, beta = 0.4, p_S = 0.4, delta_A = 60, theta_A = 0.5,
        eta_U = 0.7, eta_S = 0.5, eta_F = 0.2, p_F = 0.8, delta_P = 20,
        delta_F = 20)
})

test_that("initial_parameters divides people between the classes", {
  dem_pars <- stable_demography()
  gas_pars <- example_gas_parameters(4)
  gas_pars$prev_A <- c(0.05, 0.1, 0.15, 0.2)
  gas_pars$prev_R <- c(0.1, 0.2, 0.3, 0.4)
  gas_pars$beta <- 0.02
  ## (the adjustment of carriage for the season is tested separately)
  gas_pars$prev_A_mean <- FALSE
  pars1 <- model_parameters(gas_pars, demographic_pars = dem_pars)

  ## one class: the starting position of the model without classes
  n_a <- round(dem_pars$N0 * gas_pars$prev_A)
  n_r <- round((dem_pars$N0 - n_a) * gas_pars$prev_R)
  expect_equal(pars1$A0, array(n_a, c(4, 1, 1)))
  expect_equal(pars1$R0, array(n_r, c(4, 1, 1)))
  expect_equal(pars1$U0, array(dem_pars$N0 - n_a - n_r, c(4, 1)))
  for (nm in c("E0", "S0", "P0", "F0")) {
    k <- pars1[[sub("0", "", paste0("k_", nm))]]
    expect_equal(pars1[[nm]], array(0, c(4, 1, k)))
  }

  ## several classes: the same people, divided between them
  gas_pars$n_class <- 3
  gas_pars$eta_U <- 0.6
  pars3 <- model_parameters(gas_pars, demographic_pars = dem_pars)
  p <- initial_exposure(pars3)
  expect_true(all(p > 0.01))

  expect_equal(dim(pars3$U0), c(4, 3))
  expect_equal(dim(pars3$A0), c(4, 3, pars3$k_A))
  expect_equal(dim(pars3$S0), c(4, 3, pars3$k_S))
  expect_equal(dim(pars3$R0), c(4, 3, pars3$k_R))
  for (nm in c("U0", "A0", "E0", "S0", "P0", "F0", "R0")) {
    expect_true(all(pars3[[nm]] >= 0))
    expect_true(all(pars3[[nm]] == round(pars3[[nm]])))
  }
  expect_equal(rowSums(pars3$U0), rowSums(pars1$U0))
  expect_equal(apply(pars3$A0, c(1, 3), sum), apply(pars1$A0, c(1, 3), sum))
  expect_equal(apply(pars3$R0, c(1, 3), sum), apply(pars1$R0, c(1, 3), sum))
  expect_true(all(pars3$E0 == 0))
  expect_true(all(pars3$F0 == 0))
  ## in the proportions asked for, to within a person
  expect_true(all(abs(pars3$U0 - rowSums(pars3$U0) * p) < 1))
  expect_true(all(abs(pars3$A0[, , 1] - n_a * p) < 1))
  expect_true(all(abs(pars3$R0[, , 1] - n_r * p) < 1))

  ## and that is where the model starts
  y <- simulate_deterministic(pars3, 0:1)
  expect_equal(y$prev_class[, , 1], p, tolerance = 1e-6)
  expect_equal(y$N[, 1], dem_pars$N0)
  expect_equal(y$prev_A[, 1], n_a / dem_pars$N0)

  ## compartments with several stages have the same number in each
  gas_pars$n_class <- 2
  pars <- model_parameters(gas_pars, demographic_pars = dem_pars)
  pars$k_A <- 3
  init <- initial_parameters(pars)
  expect_equal(dim(init$A0), c(4, 2, 3))
  expect_equal(init$A0[, , 1], init$A0[, , 2])
  expect_equal(init$A0[, , 1], init$A0[, , 3])
  expect_equal(rowSums(init$A0[, , 1]),
               round(dem_pars$N0 * gas_pars$prev_A / 3))
})

test_that("initial_parameters checks immunity", {
  pars <- exposure_parameters(n_class = 2)
  expect_silent(initial_parameters(pars))

  ## nobody can start with complete immunity that has no duration
  pars$prev_R <- 0.1
  expect_error(initial_parameters(pars),
               "'prev_R' must be 0 when there is no period of complete")
  pars$delta_R <- 10
  expect_gt(sum(initial_parameters(pars)$R0), 0)
  pars$delta_R <- NULL
  expect_error(initial_parameters(pars),
               "'prev_R' must be 0 when there is no period of complete")

  ## the prevalence of complete immunity, and the number of classes, are
  ## optional
  pars <- exposure_parameters(n_class = 1)
  pars$prev_R <- pars$n_class <- NULL
  init <- initial_parameters(pars)
  expect_equal(dim(init$U0), c(1, 1))
  expect_true(all(init$R0 == 0))

  pars$n_class <- 0
  expect_error(initial_parameters(pars), "'n_class' must be greater than 0")
  pars$n_class <- 2
  pars$prev_R <- 1.5
  expect_error(initial_parameters(pars), "'prev_R' must be between 0 and 1")
})

## ---------------------------------------------------------------------------
## 4. Fitting

example_exposure_data <- function() {
  data.frame(model_week = 1:4,
             scarlet_fever_cases = c(250, 260, 270, 280),
             igas_inc = c(40, 45, 50, 55),
             daily_pharyngitis_rate = c(10, 11, 12, 13),
             daily_scarlet_fever_rate = c(0.2, 0.25, 0.3, 0.35))
}

test_that("the single-group model can be fitted with exposure classes", {
  gas_pars <- exposure_gas_parameters(n_class = 3, beta = 0.3, k_gp = 2)
  gas_pars$prev_A <- 0.05
  gas_pars$q_F <- NULL
  gas_pars$q_F_2014 <- 0.3
  gas_pars$q_F_2020 <- 0.6

  nms <- c("beta", "eta_U", "eta_S", "prev_A")
  fixed <- gas_pars[setdiff(names(gas_pars), nms)]
  packer <- hydrogen_packer(nms, NULL, fixed)
  expect_equal(packer$names(), nms)

  x <- c(0.3, 0.7, 0.4, 0.05)
  pars <- packer$unpack(x)
  expect_equal(pars$n_class, 3)
  expect_equal(pars$rel_susceptibility, 0.7^(0:2))
  expect_equal(pars$p_symptoms, matrix(gas_pars$p_S * 0.4^(0:2), 1, 3))
  expect_equal(pars$p_scarlet_fever, matrix(gas_pars$p_F, 1, 3))
  expect_equal(dim(pars$U0), c(1, 3))
  expect_equal(pars$delta_R, 0)
  ## fitted values reach the model unchanged
  expect_equal(unlist(pars[nms]), setNames(x, nms))
  expect_equal(packer$pack(pars), x)

  data <- example_exposure_data()
  filter <- hydrogen_filter(data, 10, seed = 1L)
  ll <- dust2::dust_likelihood_run(filter, pars)
  expect_true(is.finite(ll))
  filter2 <- hydrogen_filter(data, 10, seed = 1L)
  expect_identical(dust2::dust_likelihood_run(filter2, pars), ll)

  ## the deterministic likelihood depends on the immunity parameters
  unfilter <- hydrogen_filter(data, 1, deterministic = TRUE)
  ll_det <- dust2::dust_likelihood_run(unfilter, pars)
  expect_true(is.finite(ll_det))
  expect_identical(dust2::dust_likelihood_run(unfilter, pars), ll_det)
  for (i in 2:3) {
    x2 <- x
    x2[[i]] <- 0.9
    expect_false(isTRUE(all.equal(
      dust2::dust_likelihood_run(unfilter, packer$unpack(x2)), ll_det)))
  }

  ## and can be sampled from
  likelihood <- dust2::dust_likelihood_monty(unfilter, packer)
  expect_equal(monty::monty_model_density(likelihood, x), ll_det)
})

test_that("classes with no effect do not change the likelihood", {
  gas_pars <- exposure_gas_parameters(beta = 0.3, k_gp = 2)
  gas_pars$prev_A <- 0.05
  likelihood <- function(n_class) {
    ## (the number of classes is fixed when a filter is first used)
    unfilter <- hydrogen_filter(example_exposure_data(), 1,
                                deterministic = TRUE)
    gas_pars$n_class <- n_class
    dust2::dust_likelihood_run(unfilter, model_parameters(gas_pars))
  }
  ## (the same but for the rounding of demographic flows)
  expect_equal(likelihood(4), likelihood(1), tolerance = 1e-5)
  expect_true(is.finite(likelihood(1)))
})

test_that("the age-structured model can be fitted with exposure classes", {
  ## partial immunity in place of complete immunity: no duration, and no
  ## coefficients for the initial prevalence of complete immunity by age
  gas_pars <- example_helium_parameters()
  gas_pars[c("delta_R", "p_R", "q_F",
             grep("prev_R$", names(gas_pars), value = TRUE))] <- NULL
  expect_false(any(grepl("prev_R", names(gas_pars))))

  nms <- c("beta", "eta_U", "eta_S", "eta_F", "b0_prev_A", "k_gp")
  fixed <- c(gas_pars[setdiff(names(gas_pars), nms)], list(n_class = 4L))
  packer <- helium_packer(nms, NULL, fixed)

  x <- c(2, 0.8, 0.5, 0.3, 10, 1)
  pars <- packer$unpack(x)
  n_group <- helium_age_groups()$n_group
  expect_identical(pars$n_class, 4L)
  expect_equal(pars$rel_susceptibility, 0.8^(0:3))
  expect_equal(pars$p_symptoms,
               matrix(gas_pars$p_S * 0.5^(0:3), n_group, 4, byrow = TRUE))
  expect_equal(pars$p_scarlet_fever,
               matrix(gas_pars$p_F * 0.3^(0:3), n_group, 4, byrow = TRUE))
  expect_equal(pars$delta_R, 0)
  expect_equal(pars$p_R, 0)
  expect_equal(pars$prev_R, rep(0, n_group))
  expect_equal(dim(pars$U0), c(n_group, 4))
  expect_equal(dim(pars$S0), c(n_group, 4, pars$k_S))
  expect_true(all(pars$R0 == 0))
  expect_equal(rowSums(pars$U0) + apply(pars$A0, 1, sum), pars$N0)
  expect_equal(unlist(pars[nms]), setNames(x, nms))
  expect_equal(packer$pack(pars), x)

  ## the transform gives the same, and still works with complete immunity
  transform <- helium_create_transform(NULL)
  expect_mapequal(transform(c(setNames(as.list(x), nms), fixed)), pars)
  with_r <- transform(c(example_helium_parameters(), list(n_class = 2)))
  expect_true(all(with_r$prev_R > 0))
  expect_true(all(apply(with_r$R0, 1, sum) > 0))
  expect_equal(dim(with_r$R0), c(n_group, 2, with_r$k_R))

  data <- example_helium_data()
  filter <- helium_filter(data, 3, seed = 1L)
  ll <- dust2::dust_likelihood_run(filter, pars)
  expect_true(is.finite(ll))

  unfilter <- helium_filter(data, 1, deterministic = TRUE)
  ll_det <- dust2::dust_likelihood_run(unfilter, pars)
  expect_true(is.finite(ll_det))
  for (i in 2:4) {
    x2 <- x
    x2[[i]] <- 0.95
    expect_false(isTRUE(all.equal(
      dust2::dust_likelihood_run(unfilter, packer$unpack(x2)), ll_det)))
  }

  ## the model has nobody with complete immunity
  y <- model_simulate(pars, c(0, 7, 14), n_particles = 2, seed = 1L)
  expect_true(all(y[grep("^prev_R", rownames(y)), , ] == 0))
  expect_true(all(y[grep("^R[0-9]", rownames(y)), , ] == 0))
  ## the states saved when fitting are still there
  expect_true(all(helium_saved_states() %in%
                    names(dust2::dust_unpack_index(
                      dust2::dust_system_create(model, pars)))))
})

## ---------------------------------------------------------------------------
## 5. Carriage through the season

test_that("seasonal_carriage", {
  days <- seq(0.125, 365.25, by = 0.25)

  ## no seasonality, no variation
  expect_equal(seasonal_carriage(days, 0, 100, 60), rep(1, length(days)))

  ## it is relative to the mean over the year, whatever the parameters
  for (sigma in c(0.1, 0.5, 1)) {
    for (delta_A in c(5, 30, 60, 130, 1000)) {
      expect_equal(mean(seasonal_carriage(days, sigma, 100, delta_A)), 1,
                   tolerance = 1e-6)
    }
  }
  expect_true(all(seasonal_carriage(days, 1, 100, 5) > 0))

  ## the formula
  w <- 2 * pi / 365.25
  k <- 0.5 / (w * 60)
  expect_equal(seasonal_carriage(c(0, 50, 300), 0.5, 100, 60),
               exp(k * sin(w * (c(0, 50, 300) - 100))) / besselI(k, 0))

  ## carriage peaks a quarter of a year after transmission, and is lowest a
  ## quarter of a year before; it is at its mean... nowhere in particular,
  ## but passes through 1 between the two
  x <- seasonal_carriage(days, 0.5, 100, 60)
  expect_equal(days[which.max(x)], 100 + 365.25 / 4, tolerance = 0.5 / 191)
  expect_equal(days[which.min(x)], 100 - 365.25 / 4, tolerance = 0.5 / 9)
  expect_gt(max(x), 1)
  expect_lt(min(x), 1)
  ## it repeats each year, and moves with the peak of transmission
  expect_equal(seasonal_carriage(days + 365.25, 0.5, 100, 60), x)
  expect_equal(seasonal_carriage(days + 30, 0.5, 130, 60), x)

  ## it varies more with more seasonality, and with shorter carriage
  range_of <- function(sigma, delta_A) {
    diff(range(seasonal_carriage(days, sigma, 100, delta_A)))
  }
  expect_gt(range_of(0.5, 60), range_of(0.25, 60))
  expect_gt(range_of(0.5, 30), range_of(0.5, 60))
  expect_gt(range_of(0.5, 60), range_of(0.5, 130))
  expect_lt(range_of(0.5, 1e6), 1e-3)

  ## very short carriage does not overflow
  x <- seasonal_carriage(c(100 - 365.25 / 4, 100 + 365.25 / 4), 1, 100, 0.01)
  expect_true(all(is.finite(x)))
  expect_equal(x[[1]], 0)
  expect_gt(x[[2]], 10)

  expect_error(seasonal_carriage(0, -0.1, 100, 60),
               "'sigma' must be greater than or equal to 0")
  expect_error(seasonal_carriage(0, 0.5, 100, 0),
               "'delta_A' must be greater than 0")
})

test_that("starting carriage is adjusted for the season with classes", {
  dem_pars <- stable_demography()
  gas_pars <- exposure_gas_parameters(4, n_class = 3, sigma = 0.5,
                                      t_s = 100, delta_A = 60, beta = 0.02,
                                      eta_U = 0.6)
  gas_pars$prev_A <- c(0.05, 0.1, 0.15, 0.2)
  n <- dem_pars$N0
  carriers <- function(pars) apply(pars$A0, 1, sum)

  ## with classes, prev_A is the mean over the year, and the model starts
  ## at the point of the season of day t0 (zero unless given)
  pars <- model_parameters(gas_pars, demographic_pars = dem_pars)
  season <- seasonal_carriage(0, 0.5, 100, 60)
  expect_lt(season, 0.7)
  expect_equal(carriers(pars), round(n * gas_pars$prev_A * season))
  expect_equal(rowSums(pars$U0) + carriers(pars), n)

  gas_pars$t0 <- 190
  pars_peak <- model_parameters(gas_pars, demographic_pars = dem_pars)
  season <- seasonal_carriage(190, 0.5, 100, 60)
  expect_gt(season, 1.5)
  expect_equal(carriers(pars_peak), round(n * gas_pars$prev_A * season))
  gas_pars$t0 <- NULL

  ## the spread between the classes is from the mean, so does not move
  ## with the season
  expect_equal(initial_exposure(pars_peak), initial_exposure(pars))
  expect_true(all(abs(pars$U0 / rowSums(pars$U0) -
                        pars_peak$U0 / rowSums(pars_peak$U0)) < 1e-6))
  ## and is what the model starts with
  y <- simulate_deterministic(pars_peak, 0:1)
  expect_equal(y$prev_class[, , 1], initial_exposure(pars_peak),
               tolerance = 1e-6)
  expect_equal(y$prev_A[, 1], gas_pars$prev_A * season, tolerance = 1e-6)

  ## no seasonality, no adjustment
  none <- model_parameters(modifyList(gas_pars, list(sigma = 0)),
                           demographic_pars = dem_pars)
  expect_equal(carriers(none), round(n * gas_pars$prev_A))

  ## it can be turned off
  off <- model_parameters(c(gas_pars, list(prev_A_mean = FALSE)),
                          demographic_pars = dem_pars)
  expect_equal(carriers(off), round(n * gas_pars$prev_A))
  expect_false(off$prev_A_mean)

  ## with a single class it is off unless asked for
  gas_pars$n_class <- 1
  single <- model_parameters(gas_pars, demographic_pars = dem_pars)
  expect_equal(carriers(single), round(n * gas_pars$prev_A))
  on <- model_parameters(c(gas_pars, list(prev_A_mean = TRUE)),
                         demographic_pars = dem_pars)
  expect_equal(carriers(on),
               round(n * gas_pars$prev_A * seasonal_carriage(0, 0.5, 100,
                                                             60)))

  ## nobody can be more than a carrier: short carriage, at its peak
  gas_pars$n_class <- 3
  gas_pars$prev_A <- rep(0.5, 4)
  gas_pars$delta_A <- 10
  gas_pars$t0 <- 190
  full <- model_parameters(gas_pars, demographic_pars = dem_pars)
  expect_gt(seasonal_carriage(190, 0.5, 100, 10), 2)
  expect_equal(carriers(full), n)
  expect_true(all(full$U0 == 0))
})

test_that("the seasonal adjustment starts the model on its cycle", {
  ## Run a seasonal model until it settles; take the mean of its carriage
  ## over the last year; and start it again from that
  dem_pars <- stable_demography()
  dem_pars$gamma <- matrix(c(4, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
                           4, 4) / sum(dem_pars$N0)
  gas_pars <- exposure_gas_parameters(4, n_class = 4, beta = 0.4,
                                      sigma = 0.5, t_s = 100, p_S = 0.4,
                                      delta_A = 60, theta_A = 0.5,
                                      eta_U = 0.7, eta_S = 0.5,
                                      prev_A_mean = FALSE)
  pars <- model_parameters(gas_pars, demographic_pars = dem_pars)
  ## (a whole number of years, to the nearest day, so that the model is
  ## at the same point of the season each time)
  end <- round(400 * 365.25)
  y <- simulate_deterministic(pars, c(end - 7305, end - rev(seq(0, 364, 7))))
  n <- dim(y$prev_A)[[2]]
  settled <- y$prev_class[, , n]
  carriage <- y$prev_A[, n]
  carriage_mean <- rowMeans(y$prev_A[, -1])
  expect_equal(settled, y$prev_class[, , 1], tolerance = 1e-3)
  expect_true(all(carriage > 0.001))
  ## people are spread over the classes, and carriage varies with the season
  expect_true(all(apply(settled, 1, max) < 0.9))
  expect_lt(mean(carriage / carriage_mean), 0.7)

  ## the adjustment is close to the model's own
  season <- seasonal_carriage(end, 0.5, 100, 60)
  expect_equal(season, mean(carriage / carriage_mean), tolerance = 0.05)

  restart <- function(prev_A, prev_A_mean) {
    gas_pars$prev_A <- prev_A
    gas_pars$prev_A_mean <- prev_A_mean
    gas_pars$t0 <- end
    dem_pars$N0 <- round(y$N[, n])
    pars <- model_parameters(gas_pars, demographic_pars = dem_pars)
    z <- simulate_deterministic(pars, round(seq(0, 10) * 365.25))
    list(class = max(abs(z$prev_class - c(settled))),
         carriage = range(colMeans(z$prev_A / carriage)))
  }
  ## from mean carriage, adjusted: the model stays where it settled
  adjusted <- restart(carriage_mean, TRUE)
  expect_lt(adjusted$class, 0.02)
  expect_gt(adjusted$carriage[[1]], 0.9)
  expect_lt(adjusted$carriage[[2]], 1.1)

  ## from mean carriage, not adjusted, carriage is off its cycle
  unadjusted <- restart(carriage_mean, FALSE)
  expect_gt(unadjusted$carriage[[2]], 1.5)
  expect_gt(unadjusted$class, 2 * adjusted$class)
  ## and from the carriage at the start, taken for the mean, the classes
  ## are wrong
  from_start <- restart(carriage, FALSE)
  expect_gt(from_start$class, 5 * adjusted$class)
})

## ---------------------------------------------------------------------------
## 6. Scarlet fever by exposure class

test_that("scarlet fever follows the class exactly", {
  ## nobody is infected, so the only movement is of those incubating at
  ## the start, in every age group and class
  pars <- exposure_parameters(n_group = 2, n_class = 3, beta = 0, p_F = 0.4)
  rel <- c(1, 0.5, 0.1)
  pars$p_scarlet_fever <- 0.4 * matrix(rel, 2, 3, byrow = TRUE)
  pars <- clear_initial(pars)
  e0 <- matrix(c(1e4, 5e3, 2.2e4, 3e3, 3e4, 1.7e4), 2, 3)
  pars$E0[, , 1] <- e0
  pars$U0[] <- 1e5
  y <- simulate_deterministic(pars, 0:1)

  ## after a day, those whose incubation has ended have pharyngitis, or
  ## are on the way to scarlet fever, in a proportion that depends on class;
  ## all of them are counted as cases of pharyngitis
  ended <- e0 * (1 - exp(-1 / pars$delta_E))
  to_scarlet_fever <- ended * rep(0.4 * rel, each = 2)
  expect_equal(y$E[, , 1, 2], e0 - ended, tolerance = 1e-12)
  expect_equal(y$P[, , 1, 2], to_scarlet_fever, tolerance = 1e-12)
  expect_equal(y$S[, , 1, 2], ended - to_scarlet_fever, tolerance = 1e-12)
  expect_equal(y$gas_pharyngitis_inc_by_group[, 2],
               rowSums(ended), tolerance = 1e-12)
  expect_equal(length(unique(c(to_scarlet_fever))), 6)
})

test_that("a class that does not get scarlet fever gets pharyngitis", {
  pars <- exposure_parameters(n_class = 2, p_S = 1, p_F = 0.5)
  pars$p_scarlet_fever[1, ] <- c(0.5, 0)
  pars <- clear_initial(pars)
  pars$U0[1, 2] <- 9e5
  pars$E0[1, 2, 1] <- 1e5
  y <- simulate_unpacked(pars, seq(0, 182, by = 7), n_particles = 3)

  expect_true(all(y$infections_inc[, -1] > 0))
  expect_true(all(y$gas_pharyngitis_inc[, -1] > 0))
  expect_true(all(y$P == 0))
  expect_true(all(y$F == 0))
  expect_true(all(y$scarlet_fever_inc == 0))
  expect_true(all(y$scarlet_fever_cases == 0))

  ## while the first class does
  pars <- clear_initial(pars)
  pars$U0[1, 1] <- 9e5
  pars$E0[1, 1, 1] <- 1e5
  y <- simulate_unpacked(pars, c(0, 7, 14), n_particles = 3)
  expect_true(all(y$scarlet_fever_inc[, -1] > 0))
  expect_true(all(y$P[1, 1, 1, , -1] > 0))
  expect_true(all(y$P[1, 2, 1, , 2] == 0))
})

test_that("immunity to scarlet fever leaves pharyngitis in adults", {
  ## Four age groups that mix evenly, run until the model settles. With
  ## immunity against scarlet fever that builds with exposure, scarlet fever
  ## falls with age faster than pharyngitis does.
  rates <- function(...) {
    pars <- exposure_parameters(n_group = 4, n_class = 4, beta = 1,
                                p_S = 0.4, p_F = 0.1, delta_A = 60,
                                theta_A = 0.5, eta_U = 0.7, eta_S = 0.8, ...,
                                demographic_pars = stable_demography())
    y <- simulate_deterministic(pars, c(290, 300) * 364)
    expect_equal(y$prev_class[, , 2], y$prev_class[, , 1], tolerance = 1e-6)
    list(pharyngitis = y$gas_pharyngitis_inc_by_group[, 2] / y$N[, 2],
         scarlet_fever = y$scarlet_fever_inc_by_group[, 2] / y$N[, 2])
  }
  ## without it, a tenth of symptomatic infections are scarlet fever at
  ## every age (cases of pharyngitis are all symptomatic infections)
  none <- rates()
  expect_equal(none$scarlet_fever / none$pharyngitis,
               rep(0.1, 4), tolerance = 1e-3)

  immune <- rates(eta_F = 0.2)
  share <- immune$scarlet_fever /
    (immune$scarlet_fever + immune$pharyngitis)
  expect_true(all(diff(share) < 0))
  expect_lt(share[[1]], 0.1)
  expect_lt(share[[4]], share[[1]] / 2)
  ## oldest relative to youngest: scarlet fever falls further
  expect_lt(immune$scarlet_fever[[4]] / immune$scarlet_fever[[1]],
            immune$pharyngitis[[4]] / immune$pharyngitis[[1]] / 2)
  ## and adults keep most of their pharyngitis
  expect_gt(immune$pharyngitis[[4]] / immune$pharyngitis[[1]], 0.3)
  expect_true(all(immune$pharyngitis > none$pharyngitis))
})


test_that("the probability of scarlet fever can differ by age", {
  pars <- example_helium_parameters()
  transform <- helium_create_transform(demographic_parameters(17))
  ## the same at every age unless given
  base <- transform(pars)$p_scarlet_fever
  expect_equal(dim(base), c(17, 1))
  expect_equal(c(base), rep(pars$p_F, 17))
  by_age <- transform(c(pars, rel_scarlet_fever_00 = 0.2,
                        rel_scarlet_fever_05_14 = 3))
  expect_equal(c(by_age$p_scarlet_fever),
               pars$p_F * c(0.2, 1, 3, 3, rep(1, 13)))
  expect_false("rel_scarlet_fever_age" %in% names(by_age))
  expect_error(transform(c(pars, rel_scarlet_fever_04 = 0.2)),
               "unknown parameter 'rel_scarlet_fever_04'")
  expect_error(transform(c(pars, rel_scarlet_fever_00 = -1)),
               "'rel_scarlet_fever_age' must be greater than or equal to 0")
  expect_error(transform(c(pars, rel_scarlet_fever_00 = 1 / pars$p_F + 1)),
               "'p_scarlet_fever' must be between 0 and 1")

  ## with exposure classes, the effects of age and of class multiply
  gas_pars <- exposure_gas_parameters(n_group = 2, n_class = 3, p_F = 0.4,
                                      eta_F = 0.5)
  gas_pars$rel_scarlet_fever_age <- c(0.2, 1.5)
  p <- model_parameters(gas_pars, demographic_pars = closed_demography(2))
  expect_equal(p$p_scarlet_fever, 0.4 * outer(c(0.2, 1.5), c(1, 0.5, 0.25)))
  expect_equal(p$p_symptoms, matrix(gas_pars$p_S, 2, 3))
  gas_pars$rel_scarlet_fever_age <- 1
  expect_error(
    model_parameters(gas_pars, demographic_pars = closed_demography(2)),
    "'rel_scarlet_fever_age' must be of length 2")

  ## nobody in an age group with a relative probability of zero has scarlet
  ## fever, and nothing else about their infections changes
  times <- seq(0, 70, by = 7)
  base <- simulate_deterministic(transform(pars), times)
  none <- simulate_deterministic(
    transform(c(pars, rel_scarlet_fever_00 = 0)), times)
  expect_true(all(none$scarlet_fever_inc_by_group[1, ] == 0))
  expect_true(any(base$scarlet_fever_inc_by_group[1, ] > 0))
  expect_true(all(none$scarlet_fever_inc_by_group[2, -1] > 0))
})


test_that("the starting classes allow for scarlet fever that differs by age", {
  ## scarlet fever lasts longer than pharyngitis, so where it is less likely
  ## infections are over sooner and people move up the classes faster
  pars <- exposure_parameters(n_group = 2, n_class = 3, beta = 0.3,
                              eta_U = 0.7, p_S = 0.8, p_F = 0.5,
                              demographic_pars = demographic_parameters(2))
  pars$delta_F <- 60
  base <- initial_exposure(pars)
  expect_equal(rowSums(base), c(1, 1))
  pars$p_scarlet_fever[1, ] <- 0
  by_age <- initial_exposure(pars)
  expect_equal(rowSums(by_age), c(1, 1))
  expect_lt(by_age[1, 1], base[1, 1])
  expect_gt(by_age[1, 3], base[1, 3])
})

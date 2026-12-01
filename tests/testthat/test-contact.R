## The contact matrix `m` holds rates of contact between people: the contacts
## that a person in group i has with group j are m[i, j] * N[j] / sum(N).
## (That the force of infection follows this, for groups of different
## sizes, is checked step by step in test-exposure.R.)

contact_pars <- function(n, carriers, m = matrix(c(2, 0.5, 0.5, 1), 2, 2),
                         m_school = NULL) {
  dem_pars <- list(N0 = n, alpha = 0, omega = c(0, 0), r_age = 0, m = m)
  gas_pars <- example_gas_parameters(2)
  gas_pars$beta <- 1
  gas_pars$sigma <- 0
  gas_pars$m_school <- m_school
  pars <- model_parameters(gas_pars, demographic_pars = dem_pars)
  for (nm in c("U0", "A0", "E0", "S0", "P0", "F0", "R0")) {
    pars[[nm]][] <- 0
  }
  pars$U0[, 1] <- n - carriers
  pars$A0[, 1, 1] <- carriers
  pars
}

## Infections in each age group over the first week with transmission
infections_by_group <- function(pars) {
  y <- simulate_deterministic(pars, c(1, 8))
  y$U[, 1, 1] - y$U[, 1, 2]
}

test_that("contacts between age groups balance, whatever their sizes", {
  ## Carriers in one group only. The infections they cause in the other
  ## group, for each carrier and each person who could be infected, are the
  ## same in both directions, although one group is five times the other.
  n <- c(1e6, 5e6)
  k <- 1000
  from_1 <- infections_by_group(contact_pars(n, c(k, 0)))[[2]] / n[[2]]
  from_2 <- infections_by_group(contact_pars(n, c(0, k)))[[1]] / n[[1]]
  expect_gt(from_1, 0)
  expect_equal(from_1, from_2, tolerance = 1e-3)
})

test_that("contact does not change as the whole population grows", {
  n <- c(1e6, 5e6)
  carriers <- c(2000, 500)
  x1 <- infections_by_group(contact_pars(n, carriers))
  x2 <- infections_by_group(contact_pars(2 * n, 2 * carriers))
  expect_equal(x2, 2 * x1, tolerance = 1e-12)
})

test_that("contact with an age group follows its size", {
  ## With the same prevalence of carriage everywhere and uniform mixing, the
  ## force of infection is the same whatever the split between age groups
  m <- matrix(1, 2, 2)
  x1 <- infections_by_group(contact_pars(c(3e6, 3e6), c(3000, 3000), m))
  x2 <- infections_by_group(contact_pars(c(1e6, 5e6), c(1000, 5000), m))
  expect_equal(sum(x1), sum(x2), tolerance = 1e-9)
  expect_equal(x2[[2]] / x2[[1]], 5, tolerance = 1e-6)
})

test_that("the contact matrices must be symmetric", {
  n <- c(1e6, 5e6)
  expect_error(contact_pars(n, c(1, 1), matrix(c(2, 0.5, 0.6, 1), 2, 2)),
               "'m' must be symmetric")
  expect_error(
    contact_pars(n, c(1, 1), m_school = matrix(c(1, 0.2, 0.3, 0.5), 2, 2)),
    "'m_school' must be symmetric")
})

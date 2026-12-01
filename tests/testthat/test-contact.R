## Contact between age groups. The model takes the pairwise contact
## intensity gamma[i, j] (contacts per day between one person in group i
## and one in group j), and makes from it the per-capita contact matrix
## C[i, j] = gamma[i, j] * N[j] with the current size of each age group.
## (That the force of infection follows this, for groups of different
## sizes, is checked step by step in test-exposure.R.)

contact_pars <- function(n, carriers,
                         gamma = matrix(c(2, 0.5, 0.5, 1), 2, 2) / 6e6,
                         gamma_school = NULL, ...) {
  dem_pars <- list(N0 = n, alpha = 0, omega = c(0, 0), r_age = 0,
                   gamma = gamma)
  dem_pars[names(list(...))] <- list(...)
  gas_pars <- example_gas_parameters(2)
  gas_pars$beta <- 1
  gas_pars$sigma <- 0
  gas_pars$gamma_school <- gamma_school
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

test_that("contacts per person are the row sums of the per-capita matrix", {
  n <- c(1e6, 5e6)
  gamma <- matrix(c(2, 0.5, 0.5, 1), 2, 2) / 6e6
  y <- simulate_deterministic(contact_pars(n, c(0, 0)), 0:2)
  ## c[i] is the sum over j of C[i, j] = gamma[i, j] * N[j]
  expect_equal(y$contacts[, 3], drop(gamma %*% n), tolerance = 1e-12)
  ## and the total contacts M[i, j] = N[i] * C[i, j] are symmetric
  M <- n * gamma * rep(n, each = 2)
  expect_equal(M, t(M))
})

test_that("contact with an age group follows its size as it changes", {
  ## The first age group grows through births and the second shrinks
  ## through deaths, with the whole population also growing. Contacts with
  ## each group follow its size, scaled by the size of the whole population
  ## at the start over its size now.
  n <- c(1e6, 5e6)
  gamma <- matrix(c(2, 0.5, 0.5, 1), 2, 2) / 6e6
  pars <- contact_pars(n, c(0, 0), alpha = 50000, omega = c(0, 0.002))
  y <- simulate_deterministic(pars, c(0, 364, 728))
  expect_gt(y$N[1, 3], 5 * n[[1]])
  expect_lt(y$N[2, 3], 0.9 * n[[2]])
  for (k in 2:3) {
    ## (the contacts saved are those of the step before)
    before <- simulate_deterministic(pars, c(0, c(364, 728)[[k - 1]] - 1))
    n_k <- before$N[, 2]
    expect_equal(y$contacts[, k], drop(gamma %*% n_k) * sum(n) / sum(n_k),
                 tolerance = 1e-12)
  }
})

test_that("contacts per person do not change as the population grows", {
  ## Uniform mixing: everyone has one contact a day, however the population
  ## and the split between age groups change
  n <- c(1e6, 5e6)
  pars <- contact_pars(n, c(0, 0), gamma = matrix(1 / 6e6, 2, 2),
                       alpha = 50000, omega = c(0, 0.002))
  y <- simulate_deterministic(pars, c(0, 364, 728))
  expect_false(isTRUE(all.equal(sum(y$N[, 3]), sum(n), tolerance = 0.1)))
  expect_equal(y$contacts[, 2:3], matrix(1, 2, 2), tolerance = 1e-12)
})

test_that("with the same intensity, contacts follow the population", {
  n <- c(1e6, 5e6)
  y1 <- simulate_deterministic(contact_pars(n, c(0, 0)), 0:2)
  y2 <- simulate_deterministic(contact_pars(2 * n, c(0, 0)), 0:2)
  expect_equal(y2$contacts[, 3], 2 * y1$contacts[, 3], tolerance = 1e-12)
})

test_that("the contact matrices must be symmetric", {
  n <- c(1e6, 5e6)
  expect_error(
    contact_pars(n, c(1, 1), matrix(c(2, 0.5, 0.6, 1), 2, 2) / 6e6),
    "'gamma' must be symmetric")
  expect_error(
    contact_pars(n, c(1, 1),
                 gamma_school = matrix(c(1, 0.2, 0.3, 0.5), 2, 2) / 6e6),
    "'gamma_school' must be symmetric")
})
